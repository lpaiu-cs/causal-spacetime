"""Blind causal-order cone-margin refiner and tight-shell spin-2 Rao observer.

Clean-room contract:
  - Accepts ONLY strict causal order relations (either via an ``order_query``
    callback or pre-packed ``(fwd_bits, bwd_bits, n)`` bitmasks) and an integer
    observer RNG seed.
  - Imports NO truth-side geometry, metric, coordinate, or sprinkling modules.
"""

from __future__ import annotations

import os
import time

os.environ.setdefault("CUPY_CACHE_IN_MEMORY", "1")

import numpy as np
from scipy.linalg import expm
from scipy.optimize import least_squares, minimize

DEFAULT_FREQUENCIES = np.arange(36.0, 321.0, 2.0)

# Exact 12-point Gauss-Legendre nodes on [0, 1] for Beta(2, 2) integral
_GL_X, _GL_WT = np.polynomial.legendre.leggauss(12)
_GL_S = 0.5 * (_GL_X + 1.0)
_GL_W = 0.5 * _GL_WT
_BETA_W = 6.0 * _GL_S * (1.0 - _GL_S) * _GL_W

_CUDA_SRC = r"""
extern "C" __global__ void pack_bool_tile_k(
    const bool* __restrict__ mat,
    unsigned int* __restrict__ bits,
    int nr, int nc, int col_word_off, int n_words)
{
    int idx = blockIdx.x * blockDim.x + threadIdx.x;
    int n_row_words = (nc + 31) >> 5;
    if (idx >= nr * n_row_words) return;
    int r = idx / n_row_words;
    int w_loc = idx % n_row_words;
    int c0 = w_loc * 32;
    int c1 = c0 + 32;
    if (c1 > nc) c1 = nc;
    unsigned int mask = 0U;
    const bool* row_ptr = mat + (long long)r * nc;
    for (int c = c0; c < c1; ++c) {
        if (row_ptr[c]) mask |= (1U << (c - c0));
    }
    bits[(long long)r * n_words + col_word_off + w_loc] = mask;
}

extern "C" __global__ void popcount_rows_k(
    const unsigned int* __restrict__ bits,
    int* __restrict__ counts,
    int n, int n_words)
{
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) return;
    const unsigned int* row = bits + (long long)i * n_words;
    int c = 0;
    for (int w = 0; w < n_words; ++w) c += __popc(row[w]);
    counts[i] = c;
}

extern "C" __global__ void interval_popcount_k(
    const unsigned int* __restrict__ fwd,
    const unsigned int* __restrict__ bwd,
    const int* __restrict__ rows,
    const int* __restrict__ cols,
    int* __restrict__ out,
    int nr, int nc, int n_words)
{
    int idx = blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= nr * nc) return;
    int ri = rows[idx / nc];
    int ci = cols[idx % nc];
    const unsigned int* fr = fwd + (long long)ri * n_words;
    const unsigned int* bc = bwd + (long long)ci * n_words;
    int c = 0;
    for (int w = 0; w < n_words; ++w) c += __popc(fr[w] & bc[w]);
    out[idx] = c;
}

extern "C" __global__ void check_order_k(
    const unsigned int* __restrict__ fwd,
    const int* __restrict__ rows,
    const int* __restrict__ cols,
    unsigned char* __restrict__ out,
    int nr, int nc, int n_words)
{
    int idx = blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= nr * nc) return;
    int ri = rows[idx / nc];
    int ci = cols[idx % nc];
    unsigned int word = fwd[(long long)ri * n_words + (ci >> 5)];
    out[idx] = (unsigned char)((word >> (ci & 31)) & 1U);
}

extern "C" __global__ void cone_overlap_k(
    const unsigned int* __restrict__ fwd,
    const unsigned int* __restrict__ bwd,
    const int* __restrict__ rows,
    const int* __restrict__ cols,
    int* __restrict__ out_pp,
    int* __restrict__ out_ff,
    int nr, int nc, int n_words)
{
    int idx = blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= nr * nc) return;
    int ri = rows[idx / nc];
    int ci = cols[idx % nc];
    const unsigned int* fr = fwd + (long long)ri * n_words;
    const unsigned int* fc = fwd + (long long)ci * n_words;
    const unsigned int* br = bwd + (long long)ri * n_words;
    const unsigned int* bc = bwd + (long long)ci * n_words;
    int cp_cnt = 0, cf_cnt = 0;
    for (int w = 0; w < n_words; ++w) {
        cp_cnt += __popc(br[w] & bc[w]);
        cf_cnt += __popc(fr[w] & fc[w]);
    }
    out_pp[idx] = cp_cnt;
    out_ff[idx] = cf_cnt;
}

extern "C" __global__ void hinge_split_k(
    const double* __restrict__ pts,
    const unsigned int* __restrict__ fwd_bits,
    const unsigned int* __restrict__ bwd_bits,
    double* __restrict__ part_out,
    unsigned long long* __restrict__ part_viol,
    int n,
    int n_words,
    int chunk_n,
    double margin)
{
    __shared__ double s_pts[256 * 4];
    int tid = threadIdx.x;
    int i = blockIdx.x * 256 + tid;
    int sy = blockIdx.y;
    bool valid_i = (i < n);

    int base_start = sy * chunk_n;
    int base_end = base_start + chunk_n;
    if (base_end > n) base_end = n;

    double ti = 0.0, xi = 0.0, yi = 0.0, zi = 0.0;
    const unsigned int* frow = nullptr;
    const unsigned int* brow = nullptr;
    if (valid_i) {
        ti = pts[4*i + 0];
        xi = pts[4*i + 1];
        yi = pts[4*i + 2];
        zi = pts[4*i + 3];
        frow = fwd_bits + (long long)i * n_words;
        brow = bwd_bits + (long long)i * n_words;
    }

    double gt = 0.0, gx = 0.0, gy = 0.0, gz = 0.0;
    double loc_loss = 0.0;
    unsigned long long loc_viol = 0ULL;

    for (int base = base_start; base < base_end; base += 256) {
        int j_load = base + tid;
        if (j_load < n) {
            s_pts[4*tid + 0] = pts[4*j_load + 0];
            s_pts[4*tid + 1] = pts[4*j_load + 1];
            s_pts[4*tid + 2] = pts[4*j_load + 2];
            s_pts[4*tid + 3] = pts[4*j_load + 3];
        }
        __syncthreads();

        if (valid_i) {
            int w_start = base >> 5;
            int w_end = w_start + 8;
            if (w_end > n_words) w_end = n_words;
            for (int w = w_start; w < w_end; ++w) {
                unsigned int fm = frow[w];
                unsigned int bm = brow[w];
                int j0 = w * 32;
                int j1 = j0 + 32;
                if (j1 > n) j1 = n;
                for (int j = j0; j < j1; ++j) {
                    if (j == i) continue;
                    int bit = j - j0;
                    int loc = j - base;
                    bool f_pos = ((fm >> bit) & 1U) != 0U;
                    bool b_pos = ((bm >> bit) & 1U) != 0U;

                    double dt = s_pts[4*loc + 0] - ti;
                    double dx = s_pts[4*loc + 1] - xi;
                    double dy = s_pts[4*loc + 2] - yi;
                    double dz = s_pts[4*loc + 3] - zi;
                    double r2 = dx*dx + dy*dy + dz*dz + 1e-30;

                    bool act_ij;
                    if (f_pos) {
                        double th = dt - margin;
                        act_ij = (th <= 0.0) || (r2 > th * th);
                    } else {
                        double th = dt + margin;
                        act_ij = (th > 0.0) && (r2 < th * th);
                    }
                    bool act_ji;
                    if (b_pos) {
                        double th = -dt - margin;
                        act_ji = (th <= 0.0) || (r2 > th * th);
                    } else {
                        double th = -dt + margin;
                        act_ji = (th > 0.0) && (r2 < th * th);
                    }
                    if (!act_ij && !act_ji) continue;

                    double r = sqrt(r2);
                    double sv_ij = 0.0, sv_ji = 0.0;
                    if (act_ij) {
                        double s_ij = f_pos ? 1.0 : -1.0;
                        double g_ij = dt - r;
                        double v_ij = margin - s_ij * g_ij;
                        if (v_ij > 0.0) {
                            loc_loss += 0.5 * v_ij * v_ij;
                            if (s_ij * g_ij < 0.0) loc_viol += 1ULL;
                            sv_ij = s_ij * v_ij;
                        }
                    }
                    if (act_ji) {
                        double s_ji = b_pos ? 1.0 : -1.0;
                        double g_ji = -dt - r;
                        double v_ji = margin - s_ji * g_ji;
                        if (v_ji > 0.0) {
                            sv_ji = s_ji * v_ji;
                        }
                    }
                    if (sv_ij != 0.0 || sv_ji != 0.0) {
                        gt += (sv_ij - sv_ji);
                        double coeff = -(sv_ij + sv_ji) / r;
                        gx += coeff * dx;
                        gy += coeff * dy;
                        gz += coeff * dz;
                    }
                }
            }
        }
        __syncthreads();
    }

    if (valid_i) {
        long long off = ((long long)sy * n + i) * 5;
        part_out[off + 0] = gt;
        part_out[off + 1] = gx;
        part_out[off + 2] = gy;
        part_out[off + 3] = gz;
        part_out[off + 4] = loc_loss;
        part_viol[(long long)sy * n + i] = loc_viol;
    }
}

extern "C" __global__ void reduce_hinge_k(
    const double* __restrict__ pts,
    const double* __restrict__ part_out,
    const unsigned long long* __restrict__ part_viol,
    double* __restrict__ grad,
    double* __restrict__ loss_per_i,
    unsigned long long* __restrict__ viol_per_i,
    int n,
    int split_j,
    double margin,
    double tip_weight)
{
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) return;
    double gt = 0.0, gx = 0.0, gy = 0.0, gz = 0.0, loc_loss = 0.0;
    unsigned long long loc_viol = 0ULL;
    for (int sy = 0; sy < split_j; ++sy) {
        long long off = ((long long)sy * n + i) * 5;
        gt += part_out[off + 0];
        gx += part_out[off + 1];
        gy += part_out[off + 2];
        gz += part_out[off + 3];
        loc_loss += part_out[off + 4];
        loc_viol += part_viol[(long long)sy * n + i];
    }
    if (tip_weight > 0.0) {
        double tip_m = (margin > 1.0e-4) ? margin : 1.0e-4;
        double ti = pts[4*i + 0], xi = pts[4*i + 1];
        double yi = pts[4*i + 2], zi = pts[4*i + 3];
        double r0 = sqrt(xi*xi + yi*yi + zi*zi + 1e-30);
        double vm = tip_m - (ti - r0);
        if (vm > 0.0) {
            loc_loss += 0.5 * tip_weight * vm * vm;
            gt += -tip_weight * vm;
            double cm = tip_weight * vm / r0;
            gx += cm * xi; gy += cm * yi; gz += cm * zi;
        }
        double vp = tip_m - ((1.0 - ti) - r0);
        if (vp > 0.0) {
            loc_loss += 0.5 * tip_weight * vp * vp;
            gt += tip_weight * vp;
            double cp_ = tip_weight * vp / r0;
            gx += cp_ * xi; gy += cp_ * yi; gz += cp_ * zi;
        }
    }
    grad[4*i + 0] = gt;
    grad[4*i + 1] = gx;
    grad[4*i + 2] = gy;
    grad[4*i + 3] = gz;
    loss_per_i[i] = loc_loss;
    viol_per_i[i] = loc_viol;
}

extern "C" __global__ void logbarrier_hardtip_split_k(
    const double* __restrict__ pts,
    const unsigned int* __restrict__ fwd_bits,
    const unsigned int* __restrict__ bwd_bits,
    double* __restrict__ part_out,
    int n,
    int n_words,
    int chunk_n,
    double beta)
{
    __shared__ double s_pts[256 * 4];
    int tid = threadIdx.x;
    int i = blockIdx.x * 256 + tid;
    int sy = blockIdx.y;
    bool valid_i = (i < n);

    int base_start = sy * chunk_n;
    int base_end = base_start + chunk_n;
    if (base_end > n) base_end = n;

    double ti = 0.0, xi = 0.0, yi = 0.0, zi = 0.0;
    const unsigned int* frow = nullptr;
    const unsigned int* brow = nullptr;
    if (valid_i) {
        ti = pts[4*i + 0];
        xi = pts[4*i + 1];
        yi = pts[4*i + 2];
        zi = pts[4*i + 3];
        frow = fwd_bits + (long long)i * n_words;
        brow = bwd_bits + (long long)i * n_words;
    }

    double gt = 0.0, gx = 0.0, gy = 0.0, gz = 0.0;
    double loc_loss = 0.0;
    double cut = 35.0 / beta;

    for (int base = base_start; base < base_end; base += 256) {
        int j_load = base + tid;
        if (j_load < n) {
            s_pts[4*tid + 0] = pts[4*j_load + 0];
            s_pts[4*tid + 1] = pts[4*j_load + 1];
            s_pts[4*tid + 2] = pts[4*j_load + 2];
            s_pts[4*tid + 3] = pts[4*j_load + 3];
        }
        __syncthreads();

        if (valid_i) {
            int w_start = base >> 5;
            int w_end = w_start + 8;
            if (w_end > n_words) w_end = n_words;
            for (int w = w_start; w < w_end; ++w) {
                unsigned int fm = frow[w];
                unsigned int bm = brow[w];
                int j0 = w * 32;
                int j1 = j0 + 32;
                if (j1 > n) j1 = n;
                for (int j = j0; j < j1; ++j) {
                    if (j == i) continue;
                    int bit = j - j0;
                    int loc = j - base;
                    bool f_pos = ((fm >> bit) & 1U) != 0U;
                    bool b_pos = ((bm >> bit) & 1U) != 0U;

                    double dt = s_pts[4*loc + 0] - ti;
                    double dx = s_pts[4*loc + 1] - xi;
                    double dy = s_pts[4*loc + 2] - yi;
                    double dz = s_pts[4*loc + 3] - zi;
                    double r2 = dx*dx + dy*dy + dz*dz + 1e-30;

                    bool act_ij;
                    if (f_pos) {
                        double th = dt - cut;
                        act_ij = (th <= 0.0) || (r2 > th * th);
                    } else {
                        double th = dt + cut;
                        act_ij = (th > 0.0) && (r2 < th * th);
                    }
                    bool act_ji;
                    if (b_pos) {
                        double th = -dt - cut;
                        act_ji = (th <= 0.0) || (r2 > th * th);
                    } else {
                        double th = -dt + cut;
                        act_ji = (th > 0.0) && (r2 < th * th);
                    }
                    if (!act_ij && !act_ji) continue;

                    double r = sqrt(r2);
                    double w_ij = 0.0, w_ji = 0.0;
                    if (act_ij) {
                        double s_ij = f_pos ? 1.0 : -1.0;
                        double a_ij = -beta * s_ij * (dt - r);
                        if (a_ij >= -35.0) {
                            loc_loss += (a_ij > 35.0) ? a_ij : log1p(exp(a_ij));
                            double sig_ij =
                                (a_ij > 35.0) ? 1.0 : 1.0 / (1.0 + exp(-a_ij));
                            w_ij = beta * s_ij * sig_ij;
                        }
                    }
                    if (act_ji) {
                        double s_ji = b_pos ? 1.0 : -1.0;
                        double a_ji = -beta * s_ji * (-dt - r);
                        if (a_ji >= -35.0) {
                            double sig_ji =
                                (a_ji > 35.0) ? 1.0 : 1.0 / (1.0 + exp(-a_ji));
                            w_ji = beta * s_ji * sig_ji;
                        }
                    }
                    if (w_ij != 0.0 || w_ji != 0.0) {
                        gt += (w_ij - w_ji);
                        double coeff = -(w_ij + w_ji) / r;
                        gx += coeff * dx;
                        gy += coeff * dy;
                        gz += coeff * dz;
                    }
                }
            }
        }
        __syncthreads();
    }

    if (valid_i) {
        long long off = ((long long)sy * n + i) * 5;
        part_out[off + 0] = gt;
        part_out[off + 1] = gx;
        part_out[off + 2] = gy;
        part_out[off + 3] = gz;
        part_out[off + 4] = loc_loss;
    }
}

extern "C" __global__ void reduce_hardtip_k(
    const double* __restrict__ pts,
    const double* __restrict__ part_out,
    double* __restrict__ grad,
    double* __restrict__ loss_per_i,
    int n,
    int split_j,
    double tip_wall)
{
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) return;
    double gt = 0.0, gx = 0.0, gy = 0.0, gz = 0.0, loc_loss = 0.0;
    for (int sy = 0; sy < split_j; ++sy) {
        long long off = ((long long)sy * n + i) * 5;
        gt += part_out[off + 0];
        gx += part_out[off + 1];
        gy += part_out[off + 2];
        gz += part_out[off + 3];
        loc_loss += part_out[off + 4];
    }
    if (tip_wall > 0.0) {
        double tip_m = 1.0e-4;
        double ti = pts[4*i + 0], xi = pts[4*i + 1];
        double yi = pts[4*i + 2], zi = pts[4*i + 3];
        double r0 = sqrt(xi*xi + yi*yi + zi*zi + 1e-30);
        double vm = tip_m - (ti - r0);
        if (vm > 0.0) {
            loc_loss += 0.5 * tip_wall * vm * vm;
            gt += -tip_wall * vm;
            double cm = tip_wall * vm / r0;
            gx += cm * xi; gy += cm * yi; gz += cm * zi;
        }
        double vp = tip_m - ((1.0 - ti) - r0);
        if (vp > 0.0) {
            loc_loss += 0.5 * tip_wall * vp * vp;
            gt += tip_wall * vp;
            double cp_ = tip_wall * vp / r0;
            gx += cp_ * xi; gy += cp_ * yi; gz += cp_ * zi;
        }
    }
    grad[4*i + 0] = gt;
    grad[4*i + 1] = gx;
    grad[4*i + 2] = gy;
    grad[4*i + 3] = gz;
    loss_per_i[i] = loc_loss;
}

extern "C" __global__ void cone_spin2_tiled_k(
    const double* __restrict__ pts,
    const unsigned int* __restrict__ fwd_bits,
    const unsigned int* __restrict__ bwd_bits,
    double* __restrict__ q_re,
    double* __restrict__ q_im,
    int n,
    int n_words,
    double beta,
    double min_da)
{
    __shared__ double s_pts[256 * 4];
    int tid = threadIdx.x;
    int i = blockIdx.x * 256 + tid;
    bool valid_i = (i < n);

    double ti = 0.0, zi = 0.0, y1i = 0.0, y2i = 0.0, ai = 0.0;
    const unsigned int* frow = nullptr;
    const unsigned int* brow = nullptr;
    if (valid_i) {
        ti = pts[4*i + 0];
        zi = pts[4*i + 1];
        y1i = pts[4*i + 2];
        y2i = pts[4*i + 3];
        ai = ti + zi;
        frow = fwd_bits + (long long)i * n_words;
        brow = bwd_bits + (long long)i * n_words;
    }

    double acc_re = 0.0, acc_im = 0.0;

    for (int base = 0; base < n; base += 256) {
        int j_load = base + tid;
        if (j_load < n) {
            s_pts[4*tid + 0] = pts[4*j_load + 0];
            s_pts[4*tid + 1] = pts[4*j_load + 1];
            s_pts[4*tid + 2] = pts[4*j_load + 2];
            s_pts[4*tid + 3] = pts[4*j_load + 3];
        }
        __syncthreads();

        if (valid_i) {
            int w_start = base >> 5;
            int w_end = w_start + 8;
            if (w_end > n_words) w_end = n_words;
            for (int w = w_start; w < w_end; ++w) {
                unsigned int fm = frow[w];
                unsigned int bm = brow[w];
                int j0 = w * 32;
                int j1 = j0 + 32;
                if (j1 > n) j1 = n;
                for (int j = j0; j < j1; ++j) {
                    if (j == i) continue;
                    int bit = j - j0;
                    int loc = j - base;
                    double tj = s_pts[4*loc + 0];
                    double zj = s_pts[4*loc + 1];
                    double da = (tj + zj) - ai;
                    double abs_da = fabs(da);
                    if (abs_da < min_da) continue;

                    double dy1 = s_pts[4*loc + 2] - y1i;
                    double dy2 = s_pts[4*loc + 3] - y2i;
                    double dz = zj - zi;
                    double dt = tj - ti;
                    double r = sqrt(dz*dz + dy1*dy1 + dy2*dy2 + 1e-30);

                    double s, g, ep_sign;
                    if (da > 0.0) {
                        s = ((fm >> bit) & 1U) ? 1.0 : -1.0;
                        g = dt - r;
                        ep_sign = -1.0;
                    } else {
                        s = ((bm >> bit) & 1U) ? 1.0 : -1.0;
                        g = -dt - r;
                        ep_sign = +1.0;
                    }
                    double arg = -beta * s * g;
                    if (arg < -30.0) continue;
                    double sig = (arg > 30.0) ? 1.0 : 1.0 / (1.0 + exp(-arg));
                    double denom = abs_da * (fabs(dt) + r + 1e-12);
                    double w_signed = ep_sign * s * sig;
                    acc_re += w_signed * (dy1*dy1 - dy2*dy2) / denom;
                    acc_im += w_signed * (-2.0 * dy1 * dy2) / denom;
                }
            }
        }
        __syncthreads();
    }

    if (valid_i) {
        q_re[i] = acc_re;
        q_im[i] = acc_im;
    }
}
"""

_KERNELS = None


def _get_kernels():
    global _KERNELS
    if _KERNELS is None:
        import cupy as cp

        mod = cp.RawModule(code=_CUDA_SRC)
        _KERNELS = {
            "pack": mod.get_function("pack_bool_tile_k"),
            "pop": mod.get_function("popcount_rows_k"),
            "inter": mod.get_function("interval_popcount_k"),
            "ord": mod.get_function("check_order_k"),
            "overlap": mod.get_function("cone_overlap_k"),
            "hinge_split": mod.get_function("hinge_split_k"),
            "hinge_red": mod.get_function("reduce_hinge_k"),
            "hardtip_split": mod.get_function("logbarrier_hardtip_split_k"),
            "hardtip_red": mod.get_function("reduce_hardtip_k"),
            "spin2": mod.get_function("cone_spin2_tiled_k"),
        }
    return _KERNELS


def _lorentz_matrix(omega: np.ndarray, eta: np.ndarray) -> np.ndarray:
    gen = np.zeros((4, 4), dtype=np.float64)
    gen[0, 1:] = eta
    gen[1:, 0] = eta
    wx, wy, wz = omega
    gen[1, 2], gen[2, 1] = -wz, wz
    gen[1, 3], gen[3, 1] = wy, -wy
    gen[2, 3], gen[3, 2] = -wx, wx
    return expm(gen)


def apply_g7(pts: np.ndarray, params: np.ndarray, reflect: bool = False) -> np.ndarray:
    """Apply exact 7-parameter tip-preserving conformal map on I((0,0),(1,0))."""
    log_lam = float(params[0])
    lor = _lorentz_matrix(params[1:4], params[4:7])
    lam = np.exp(log_lam)
    x = pts.copy()
    if reflect:
        x[:, 3] *= -1.0
    norm2 = -(x[:, 0] ** 2) + np.sum(x[:, 1:] ** 2, axis=1)
    inv_x = x / norm2[:, None]
    inv_x[:, 0] += 1.0
    tr = lam * (inv_x @ lor.T)
    tr[:, 0] -= 1.0
    tnorm2 = -(tr[:, 0] ** 2) + np.sum(tr[:, 1:] ** 2, axis=1)
    return tr / tnorm2[:, None]


def minkowski_to_background_chart(
    pts_mink: np.ndarray, q: float
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Map Minkowski coordinates (T, Z, Y1, Y2) to conformal null chart (u, v, y)."""
    a = pts_mink[:, 0] + pts_mink[:, 1]
    b = pts_mink[:, 0] - pts_mink[:, 1]
    if q > 0.0:
        k = np.sqrt(q)
        m_scale = 2.0 * np.tan(0.5 * k) / k
        u = np.arctan(k * m_scale * (a - 0.5)) / k
    else:
        m_scale = 1.0
        u = a - 0.5
    return u, b, pts_mink[:, 2:] * np.sqrt(2.0 * m_scale)


def _alpha_one(q: float) -> float:
    if q < 1e-6:
        return 1.0 / 6.0 + q / 90.0 + (q * q) / 945.0
    k = np.sqrt(q)
    return float((1.0 - k / np.tan(k)) / (2.0 * q))


def _m_scale(q: float) -> float:
    if q < 1e-6:
        return 1.0 + q / 12.0 + (q * q) / 120.0
    k = np.sqrt(q)
    return float(2.0 * np.tan(0.5 * k) / k)


def _rotation_to_z_axis(n_hat: np.ndarray) -> np.ndarray:
    e1 = n_hat / np.linalg.norm(n_hat)
    ref = np.array([0.0, 1.0, 0.0]) if abs(e1[1]) < 0.9 else np.array([0.0, 0.0, 1.0])
    e2 = ref - np.dot(ref, e1) * e1
    e2 /= np.linalg.norm(e2)
    e3 = np.cross(e1, e2)
    return np.vstack((e1, e2, e3))


def contract_inside_diamond(
    pts: np.ndarray, min_tip: float = 1.5e-4
) -> np.ndarray:
    """Uniformly contract toward (0.5, 0) if any point has tip margin < min_tip.

    Since X' = c + lam * (X - c) with lam > 0, every pairwise vector satisfies
    X'_j - X'_i = lam * (X_j - X_i), preserving strict causal order identically.
    """
    r = np.linalg.norm(pts[:, 1:], axis=1)
    d_min = float(np.min(np.minimum(pts[:, 0] - r, (1.0 - pts[:, 0]) - r)))
    if d_min >= min_tip:
        return pts.copy()
    eps = (min_tip - d_min) / (0.5 - d_min) + 1.0e-5
    lam = 1.0 - eps
    out = pts.copy()
    out[:, 0] = 0.5 + lam * (out[:, 0] - 0.5)
    out[:, 1:] *= lam
    return out


def _safe_apply_g7(
    pts_all: np.ndarray, p7: np.ndarray, min_tip: float = 1.0e-8
) -> tuple[np.ndarray, np.ndarray]:
    """Apply G_7 map while guaranteeing all N points stay strictly inside diamond."""
    scale = 1.0
    for _ in range(30):
        p_use = scale * p7
        cand = apply_g7(pts_all, p_use, reflect=False)
        rc = np.linalg.norm(cand[:, 1:], axis=1)
        if (
            float(np.min(np.minimum(cand[:, 0] - rc, (1.0 - cand[:, 0]) - rc)))
            >= min_tip
        ):
            return cand, p_use
        scale *= 0.5
    return pts_all.copy(), np.zeros(7, dtype=np.float64)


def fix_conformal_gauge_and_q_blind(
    pts_mink: np.ndarray,
) -> tuple[np.ndarray, float, np.ndarray]:
    """Two-stage blind conformal gauge and focusing MLE from recovered coordinates."""
    x = contract_inside_diamond(pts_mink, min_tip=2.0e-4)

    # Stage A: Isotropic q=0 conformal boost/dilation centering
    n2_0 = -(x[:, 0] ** 2) + np.sum(x[:, 1:] ** 2, axis=1)
    ln2_0 = np.log(-n2_0)

    def neg_iso(p4):
        p7 = np.array([p4[0], 0.0, 0.0, 0.0, p4[1], p4[2], p4[3]], dtype=np.float64)
        xh = apply_g7(x, p7, reflect=False)
        rh = np.linalg.norm(xh[:, 1:], axis=1)
        if np.any(xh[:, 0] - rh <= 1.0e-8) or np.any((1.0 - xh[:, 0]) - rh <= 1.0e-8):
            return 1e12
        n2h = -(xh[:, 0] ** 2) + np.sum(xh[:, 1:] ** 2, axis=1)
        if np.any(n2h >= -1e-13):
            return 1e12
        return -float(np.mean(4.0 * (p4[0] + np.log(-n2h) - ln2_0)))

    r_iso = minimize(
        neg_iso, np.zeros(4), method="BFGS", options={"gtol": 1e-6, "maxiter": 60}
    )
    if r_iso.fun < 1e11:
        p7_iso = np.array(
            [r_iso.x[0], 0.0, 0.0, 0.0, r_iso.x[1], r_iso.x[2], r_iso.x[3]],
            dtype=np.float64,
        )
        x, _ = _safe_apply_g7(x, p7_iso, min_tip=1.0e-8)
        x = contract_inside_diamond(x, min_tip=1.0e-4)

    # Stage B: 256-direction Fibonacci S^2 scan
    t_col = x[:, 0]
    z_mat = x[:, 1:]
    n_dirs = 256
    idx = np.arange(n_dirs, dtype=np.float64)
    z_f = 1.0 - 2.0 * (idx + 0.5) / n_dirs
    r_f = np.sqrt(np.maximum(1.0 - z_f * z_f, 0.0))
    phi_f = idx * np.pi * (3.0 - np.sqrt(5.0))
    dirs = np.column_stack((r_f * np.cos(phi_f), r_f * np.sin(phi_f), z_f))
    q_grid = (0.1, 0.6, 1.2, 2.5, 4.0, 6.0)

    a_all = t_col[:, None] + z_mat @ dirs.T
    valid_dir = np.all((a_all > -0.05) & (a_all < 1.05), axis=0)
    best_ll, best_dir, best_q0 = -np.inf, np.array([1.0, 0.0, 0.0]), 1.0
    for q_try in q_grid:
        ms = _m_scale(q_try)
        k = np.sqrt(q_try)
        log_norm = np.log(4.0 * ms * ms / (np.pi * _alpha_one(q_try)))
        z2 = (k * ms * (a_all[:, valid_dir] - 0.5)) ** 2
        lls = log_norm + np.mean(-2.0 * np.log1p(z2), axis=0)
        if len(lls):
            j_best = int(np.argmax(lls))
            if float(lls[j_best]) > best_ll:
                best_ll = float(lls[j_best])
                best_dir = dirs[np.flatnonzero(valid_dir)[j_best]]
                best_q0 = q_try

    rot0 = _rotation_to_z_axis(best_dir)
    x[:, 1:] = x[:, 1:] @ rot0.T

    # Joint 7-parameter MLE: boundary-aware 4096-pt Powell warmstart + full-cloud BFGS
    xv = x
    log_n2v = np.log(-(-(xv[:, 0] ** 2) + np.sum(xv[:, 1:] ** 2, axis=1)))

    r_xv = np.linalg.norm(xv[:, 1:], axis=1)
    tip_d = np.minimum(xv[:, 0] - r_xv, (1.0 - xv[:, 0]) - r_xv)
    bnd_idx = np.argsort(tip_d)[: min(64, len(xv))]
    stride_idx = np.arange(0, len(xv), max(1, len(xv) // 4096))
    sub_idx = np.unique(np.r_[bnd_idx, stride_idx])
    xv_sub = xv[sub_idx]
    log_n2v_sub = log_n2v[sub_idx]

    def _eval_neg_ll(p7_q, pts_arr, ln2_arr):
        qq = float(p7_q[0])
        if qq < 0.0 or qq > 9.4:
            return 1e12
        p7 = np.array(
            [p7_q[1], 0.0, p7_q[2], p7_q[3], p7_q[4], p7_q[5], p7_q[6]],
            dtype=np.float64,
        )
        xh = apply_g7(pts_arr, p7, reflect=False)
        rh = np.linalg.norm(xh[:, 1:], axis=1)
        if np.any(xh[:, 0] - rh <= 1.0e-8) or np.any((1.0 - xh[:, 0]) - rh <= 1.0e-8):
            return 1e12
        n2h = -(xh[:, 0] ** 2) + np.sum(xh[:, 1:] ** 2, axis=1)
        if np.any(n2h >= -1e-13):
            return 1e12
        log_jac = 4.0 * (p7_q[1] + np.log(-n2h) - ln2_arr)
        ms = _m_scale(qq)
        log_norm = np.log(4.0 * ms * ms / (np.pi * _alpha_one(qq)))
        a = xh[:, 0] + xh[:, 1]
        z2 = qq * (ms * ms) * ((a - 0.5) ** 2)
        return -float(np.mean(log_norm - 2.0 * np.log1p(z2) + log_jac))

    best_warm = None
    for q_start in dict.fromkeys((best_q0, 1.0, 4.0)):
        p0 = np.array([q_start, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0], dtype=np.float64)
        r_p = minimize(
            lambda p: _eval_neg_ll(p, xv_sub, log_n2v_sub),
            p0,
            method="Powell",
            options={"xtol": 1e-5, "ftol": 1e-8, "maxiter": 300},
        )
        full_val = _eval_neg_ll(r_p.x, xv, log_n2v)
        if best_warm is None or full_val < best_warm[0]:
            best_warm = (full_val, r_p.x)

    r_b = minimize(
        lambda p: _eval_neg_ll(p, xv, log_n2v),
        best_warm[1],
        method="BFGS",
        options={"gtol": 1e-7, "maxiter": 140},
    )
    popt = r_b.x if r_b.fun <= best_warm[0] else best_warm[1]
    q_hat = float(popt[0])
    p7_opt = np.array(
        [popt[1], 0.0, popt[2], popt[3], popt[4], popt[5], popt[6]],
        dtype=np.float64,
    )
    x_final, p7_used = _safe_apply_g7(x, p7_opt, min_tip=1.0e-8)
    x_final = contract_inside_diamond(x_final, min_tip=1.0e-4)
    return x_final, q_hat, p7_used


def _rho_q_derivs(
    a: np.ndarray, q: float
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    if q <= 1e-10:
        u = a - 0.5
        u2 = u * u
        return 1.0 - 2.0 * q * u2, -4.0 * q * u, -2.0 * u2
    k = np.sqrt(q)
    t_half = np.tan(0.5 * k)
    km = 2.0 * t_half
    dkm_dq = (1.0 + t_half * t_half) / (2.0 * k)
    u = a - 0.5
    z = km * u
    inv = 1.0 / (1.0 + z * z)
    rho = inv * inv
    return rho, -4.0 * km * z * rho * inv, -4.0 * z * u * dkm_dq * rho * inv


def beta22_integral(a1, a2, q: float):
    """Exact 12-point Gauss-Legendre Beta(2, 2) longitudinal density integral."""
    a1_b = np.asarray(a1, dtype=np.float64)[..., None]
    a2_b = np.asarray(a2, dtype=np.float64)[..., None]
    s = _GL_S
    a_mid = (1.0 - s) * a1_b + s * a2_b
    rho, dr_da, dr_dq = _rho_q_derivs(a_mid, q)
    return (
        np.sum(_BETA_W * rho, axis=-1),
        np.sum(_BETA_W * (1.0 - s) * dr_da, axis=-1),
        np.sum(_BETA_W * s * dr_da, axis=-1),
        np.sum(_BETA_W * dr_dq, axis=-1),
    )


def pf_volume_loss_grad_xq(
    x_flat: np.ndarray, q: float, p_obs: np.ndarray, f_obs: np.ndarray
) -> tuple[float, np.ndarray, float]:
    """Analytic past/future Alexandrov volume loss and gradients w.r.t. (X, q)."""
    pts = x_flat.reshape(-1, 4)
    t, z, y1, y2 = pts[:, 0], pts[:, 1], pts[:, 2], pts[:, 3]
    r2 = z * z + y1 * y1 + y2 * y2
    a = t + z

    i_tot, _, _, ditot_dq = beta22_integral(0.0, 1.0, q)
    i_tot, ditot_dq = float(i_tot), float(ditot_dq)
    inv_tot = 1.0 / i_tot
    inv_tot2 = inv_tot * inv_tot

    ip, _, dip_da, dip_dq = beta22_integral(np.zeros_like(a), a, q)
    wp = ip * inv_tot
    dwp_da = dip_da * inv_tot
    dwp_dq = (dip_dq * i_tot - ip * ditot_dq) * inv_tot2
    s2p = np.maximum(t * t - r2, 0.0)
    s4p = s2p * s2p
    rp = wp * s4p - p_obs

    i_f, dif_da, _, dif_dq = beta22_integral(a, np.ones_like(a), q)
    wf = i_f * inv_tot
    dwf_da = dif_da * inv_tot
    dwf_dq = (dif_dq * i_tot - i_f * ditot_dq) * inv_tot2
    tm = 1.0 - t
    s2f = np.maximum(tm * tm - r2, 0.0)
    s4f = s2f * s2f
    rf = wf * s4f - f_obs

    loss = 0.5 * float(np.sum(rp * rp + rf * rf))
    c_p_s, c_p_a = 4.0 * wp * s2p, dwp_da * s4p
    c_f_s, c_f_a = 4.0 * wf * s2f, dwf_da * s4f

    grad_x = np.empty_like(pts)
    grad_x[:, 0] = rp * (c_p_a + c_p_s * t) + rf * (c_f_a - c_f_s * tm)
    grad_x[:, 1] = rp * (c_p_a - c_p_s * z) + rf * (c_f_a - c_f_s * z)
    grad_x[:, 2] = -(rp * c_p_s + rf * c_f_s) * y1
    grad_x[:, 3] = -(rp * c_p_s + rf * c_f_s) * y2
    grad_q = float(np.sum(rp * dwp_dq * s4p + rf * dwf_dq * s4f))
    return loss, grad_x.ravel(), grad_q


def bitpack_from_query(order_query, n: int):
    """Build GPU bit-packed causal adjacency from a strict order_query(rows, cols)."""
    import cupy as cp

    ker = _get_kernels()["pack"]
    n_words = (n + 31) // 32
    fwd_bits = cp.zeros((n, n_words), dtype=cp.uint32)
    bwd_bits = cp.zeros((n, n_words), dtype=cp.uint32)
    tile = 4096
    for r0 in range(0, n, tile):
        r1 = min(r0 + tile, n)
        rows = np.arange(r0, r1, dtype=np.int64)
        for c0 in range(0, n, tile):
            c1 = min(c0 + tile, n)
            cols = np.arange(c0, c1, dtype=np.int64)
            fw_np, bw_np = order_query(rows, cols)
            fw = cp.asarray(fw_np, dtype=cp.bool_, order="C")
            bw = cp.asarray(bw_np, dtype=cp.bool_, order="C")
            nr, nc = r1 - r0, c1 - c0
            nw_loc = (nc + 31) // 32
            tot = nr * nw_loc
            ker(
                ((tot + 255) // 256,),
                (256,),
                (
                    fw,
                    fwd_bits[r0:r1],
                    np.int32(nr),
                    np.int32(nc),
                    np.int32(c0 >> 5),
                    np.int32(n_words),
                ),
            )
            ker(
                ((tot + 255) // 256,),
                (256,),
                (
                    bw,
                    bwd_bits[r0:r1],
                    np.int32(nr),
                    np.int32(nc),
                    np.int32(c0 >> 5),
                    np.int32(n_words),
                ),
            )
    return fwd_bits.ravel(), bwd_bits.ravel()


class BlindConeObserver:
    """Order-only joint cone-margin refiner and tight-shell spin-2 Rao detector."""

    def __init__(self, fwd_bits, bwd_bits, n: int):
        import cupy as cp

        self._cp = cp
        self._k = _get_kernels()
        self.fwd_bits = fwd_bits
        self.bwd_bits = bwd_bits
        self.n = int(n)
        self.n_words = (self.n + 31) // 32
        self.split_j = 16 if self.n >= 2048 else max(1, (self.n + 255) // 256)
        self.chunk_n = (
            (self.n + 256 * self.split_j - 1) // (256 * self.split_j)
        ) * 256
        self._d_pts = cp.empty((self.n, 4), dtype=cp.float64)
        self._d_part = cp.empty((self.split_j, self.n, 5), dtype=cp.float64)
        self._d_pviol = cp.empty((self.split_j, self.n), dtype=cp.uint64)
        self._d_grad = cp.empty((self.n, 4), dtype=cp.float64)
        self._d_loss = cp.empty(self.n, dtype=cp.float64)
        self._d_viol = cp.empty(self.n, dtype=cp.uint64)

    def get_pf(self) -> tuple[np.ndarray, np.ndarray]:
        cp = self._cp
        dp = cp.empty(self.n, dtype=cp.int32)
        df = cp.empty(self.n, dtype=cp.int32)
        grid = ((self.n + 255) // 256,)
        self._k["pop"](
            grid, (256,), (self.bwd_bits, dp, np.int32(self.n), np.int32(self.n_words))
        )
        self._k["pop"](
            grid, (256,), (self.fwd_bits, df, np.int32(self.n), np.int32(self.n_words))
        )
        return (
            dp.get().astype(np.float64) / self.n,
            df.get().astype(np.float64) / self.n,
        )

    def hinge_val_grad(
        self, x_flat: np.ndarray, margin: float = 0.0, tip_weight: float = 20.0
    ) -> tuple[float, np.ndarray, int]:
        cp = self._cp
        self._d_pts.set(x_flat.reshape(self.n, 4))
        gx = (self.n + 255) // 256
        self._k["hinge_split"](
            (gx, self.split_j),
            (256,),
            (
                self._d_pts,
                self.fwd_bits,
                self.bwd_bits,
                self._d_part,
                self._d_pviol,
                np.int32(self.n),
                np.int32(self.n_words),
                np.int32(self.chunk_n),
                np.float64(margin),
            ),
        )
        self._k["hinge_red"](
            (gx,),
            (256,),
            (
                self._d_pts,
                self._d_part,
                self._d_pviol,
                self._d_grad,
                self._d_loss,
                self._d_viol,
                np.int32(self.n),
                np.int32(self.split_j),
                np.float64(margin),
                np.float64(tip_weight),
            ),
        )
        return (
            float(cp.sum(self._d_loss).get()),
            self._d_grad.get().ravel(),
            int(cp.sum(self._d_viol).get()),
        )

    def hardtip_val_grad(
        self, x_flat: np.ndarray, beta: float, tip_wall: float
    ) -> tuple[float, np.ndarray]:
        cp = self._cp
        self._d_pts.set(x_flat.reshape(self.n, 4))
        gx = (self.n + 255) // 256
        self._k["hardtip_split"](
            (gx, self.split_j),
            (256,),
            (
                self._d_pts,
                self.fwd_bits,
                self.bwd_bits,
                self._d_part,
                np.int32(self.n),
                np.int32(self.n_words),
                np.int32(self.chunk_n),
                np.float64(beta),
            ),
        )
        self._k["hardtip_red"](
            (gx,),
            (256,),
            (
                self._d_pts,
                self._d_part,
                self._d_grad,
                self._d_loss,
                np.int32(self.n),
                np.int32(self.split_j),
                np.float64(tip_wall),
            ),
        )
        return float(cp.sum(self._d_loss).get()), self._d_grad.get().ravel()

    def blind_volume_init(self, seed: int) -> np.ndarray:
        cp = self._cp
        n = self.n
        n_words = self.n_words

        def interval_fracs(r_ids, c_ids):
            dr = cp.asarray(r_ids, dtype=cp.int32)
            dc = cp.asarray(c_ids, dtype=cp.int32)
            out = cp.empty(len(r_ids) * len(c_ids), dtype=cp.int32)
            self._k["inter"](
                ((out.size + 255) // 256,),
                (256,),
                (
                    self.fwd_bits,
                    self.bwd_bits,
                    dr,
                    dc,
                    out,
                    np.int32(len(r_ids)),
                    np.int32(len(c_ids)),
                    np.int32(n_words),
                ),
            )
            return out.get().reshape(len(r_ids), len(c_ids)).astype(np.float64) / n

        def check_order(r_ids, c_ids):
            dr = cp.asarray(r_ids, dtype=cp.int32)
            dc = cp.asarray(c_ids, dtype=cp.int32)
            out = cp.empty(len(r_ids) * len(c_ids), dtype=cp.uint8)
            self._k["ord"](
                ((out.size + 255) // 256,),
                (256,),
                (
                    self.fwd_bits,
                    dr,
                    dc,
                    out,
                    np.int32(len(r_ids)),
                    np.int32(len(c_ids)),
                    np.int32(n_words),
                ),
            )
            return out.get().reshape(len(r_ids), len(c_ids)).astype(bool)

        p, f = self.get_pf()
        sp = np.sqrt(np.maximum(p, 0.0))
        sf = np.sqrt(np.maximum(f, 0.0))
        t_hat = 0.5 * (1.0 + sp - sf)
        r2_hat = np.maximum(t_hat**2 - sp, 0.0)

        rng_a = np.random.default_rng(seed)
        early_cand = np.flatnonzero((t_hat >= 0.12) & (t_hat <= 0.32) & (f >= 0.15))
        late_cand = np.flatnonzero((t_hat >= 0.68) & (t_hat <= 0.88) & (p >= 0.15))

        # Unbiased biclique draw (reject only rank-collapsed sing[2]/sing[0] < 0.02)
        best_biclique = None
        for _draw in range(4):
            early_pool = rng_a.choice(
                early_cand, size=min(128, len(early_cand)), replace=False
            )
            late_pool = rng_a.choice(
                late_cand, size=min(128, len(late_cand)), replace=False
            )
            mu_pool = interval_fracs(early_pool, late_pool)
            ord_pool = check_order(early_pool, late_pool) & (mu_pool > 2.0 / n)

            chosen_e: list[int] = []
            avail_l = np.ones(len(late_pool), dtype=bool)
            for _ in range(10):
                best_i, best_sc = -1, -1.0
                for i in range(len(early_pool)):
                    if i in chosen_e:
                        continue
                    cnt = int(np.count_nonzero(avail_l & ord_pool[i]))
                    if cnt < 10:
                        continue
                    if not chosen_e:
                        sc = float(cnt)
                    else:
                        div = min(
                            float(
                                np.linalg.norm(
                                    np.sqrt(mu_pool[i]) - np.sqrt(mu_pool[j])
                                )
                            )
                            for j in chosen_e
                        )
                        sc = div * (cnt**0.5)
                    if sc > best_sc:
                        best_sc, best_i = sc, i
                if best_i < 0:
                    break
                chosen_e.append(best_i)
                avail_l &= ord_pool[best_i]

            cand_l = np.flatnonzero(avail_l)
            if len(chosen_e) < 6 or len(cand_l) < 6:
                continue
            chosen_l = [
                int(
                    cand_l[
                        np.argmax(np.mean(mu_pool[np.ix_(chosen_e, cand_l)], axis=0))
                    ]
                )
            ]
            while len(chosen_l) < min(10, len(cand_l)):
                best_j, best_div = -1, -1.0
                for j in cand_l:
                    if int(j) in chosen_l:
                        continue
                    div = min(
                        float(
                            np.linalg.norm(
                                np.sqrt(mu_pool[chosen_e, j])
                                - np.sqrt(mu_pool[chosen_e, k])
                            )
                        )
                        for k in chosen_l
                    )
                    if div > best_div:
                        best_div, best_j = div, int(j)
                if best_j < 0:
                    break
                chosen_l.append(best_j)

            e_try = early_pool[chosen_e]
            l_try = late_pool[chosen_l]
            mu_try = mu_pool[np.ix_(chosen_e, chosen_l)]
            ta_try, tb_try = t_hat[e_try], t_hat[l_try]
            ra_try, rb_try = r2_hat[e_try], r2_hat[l_try]
            gram_try = 0.5 * (
                ra_try[:, None]
                + rb_try[None, :]
                - (ta_try[:, None] - tb_try[None, :]) ** 2
                + np.sqrt(np.maximum(mu_try, 0.0))
            )
            u_try, sing_try, vh_try = np.linalg.svd(gram_try, full_matrices=False)
            ratio = (
                float(sing_try[2]) / max(float(sing_try[0]), 1e-12)
                if len(sing_try) >= 3
                else 0.0
            )
            if best_biclique is None or ratio > best_biclique[0]:
                best_biclique = (ratio, e_try, l_try, mu_try, u_try, sing_try, vh_try)
            if ratio >= 0.02:
                break

        _, early_ids, late_ids, mu_ab, u_s, sing, vh_s = best_biclique
        na, nb = len(early_ids), len(late_ids)
        ta0, tb0 = t_hat[early_ids], t_hat[late_ids]
        ra0, rb0 = r2_hat[early_ids], r2_hat[late_ids]
        za0 = u_s[:, :3] * np.sqrt(np.maximum(sing[:3], 1e-12))
        zb0 = vh_s[:3].T * np.sqrt(np.maximum(sing[:3], 1e-12))

        p_anc = p[np.r_[early_ids, late_ids]]
        f_anc = f[np.r_[early_ids, late_ids]]
        best_anc = None
        for sgn_idx in range(4):
            z_a_try = za0.copy()
            z_b_try = zb0.copy()
            if sgn_idx in (1, 3):
                z_a_try[:, 2] *= -1
                z_b_try[:, 2] *= -1

            def unpack_m(v):
                return np.array(
                    [
                        [np.exp(v[0]), 0.0, 0.0],
                        [v[3], np.exp(v[1]), 0.0],
                        [v[4], v[5], np.exp(v[2])],
                    ]
                )

            def norm_res(v, za_t=z_a_try, zb_t=z_b_try):
                mat = unpack_m(v)
                aa = za_t @ mat
                bb = np.linalg.solve(mat, zb_t.T).T
                return np.r_[
                    np.sum(aa**2, axis=1) - ra0, np.sum(bb**2, axis=1) - rb0
                ]

            v0 = np.zeros(6) if sgn_idx < 2 else rng_a.normal(scale=0.3, size=6)
            fit_m = least_squares(norm_res, v0, bounds=(-4, 4), max_nfev=300)
            mat = unpack_m(fit_m.x)
            aa = z_a_try @ mat
            bb = np.linalg.solve(mat, z_b_try.T).T
            x_init = np.vstack(
                (np.column_stack((ta0, aa)), np.column_stack((tb0, bb)))
            ).ravel()

            def anc_res(x):
                pts_a = x.reshape(na + nb, 4)
                t_a, z_a = pts_a[:, 0], pts_a[:, 1:]
                r2_a = np.sum(z_a**2, axis=1)
                pred_p = np.maximum(t_a**2 - r2_a, 0.0) ** 2
                pred_f = np.maximum((1.0 - t_a) ** 2 - r2_a, 0.0) ** 2
                dt = t_a[None, na:] - t_a[:na, None]
                dz2 = np.sum((z_a[None, na:, :] - z_a[:na, None, :]) ** 2, axis=-1)
                pred_ab = np.maximum(dt**2 - dz2, 0.0) ** 2
                return np.r_[pred_p - p_anc, pred_f - f_anc, (pred_ab - mu_ab).ravel()]

            fit_j = least_squares(anc_res, x_init, max_nfev=200)
            if best_anc is None or float(fit_j.cost) < best_anc[0]:
                best_anc = (float(fit_j.cost), fit_j.x.reshape(na + nb, 4))

        anc_pts = best_anc[1]
        anc_ids = np.r_[early_ids, late_ids]

        def triangulate_from_anchors(anchor_ids, anchor_pts, target_ids):
            nt = len(target_ids)
            ord_at = check_order(anchor_ids, target_ids)
            ord_ta = check_order(target_ids, anchor_ids).T
            mu_at = interval_fracs(anchor_ids, target_ids)
            mu_ta = interval_fracs(target_ids, anchor_ids).T
            use_at = ord_at & (mu_at > 0.0)
            use_ta = ord_ta & (mu_ta > 0.0)
            use = use_at | use_ta
            mu_use = np.where(use_at, mu_at, np.where(use_ta, mu_ta, 0.0))

            t_t = t_hat[target_ids]
            r2_t = r2_hat[target_ids]
            t_k = anchor_pts[:, 0]
            z_k = anchor_pts[:, 1:]
            r2_k = np.sum(z_k**2, axis=1)

            rhs = 0.5 * (
                r2_k[:, None]
                + r2_t[None, :]
                - (t_t[None, :] - t_k[:, None]) ** 2
                + np.sqrt(np.maximum(mu_use, 0.0))
            )
            z_out = np.zeros((nt, 3), dtype=np.float64)
            cnt_ok = np.zeros(nt, dtype=np.int32)
            for i in range(nt):
                m = use[:, i]
                c = int(np.count_nonzero(m))
                cnt_ok[i] = c
                if c >= 3:
                    a_mat = z_k[m]
                    b_vec = rhs[m, i]
                    w = np.maximum(mu_use[m, i], 1e-6) ** 0.25
                    aw = a_mat * w[:, None]
                    bw = b_vec * w
                    z_out[i] = np.linalg.solve(
                        aw.T @ aw + 1e-8 * np.eye(3), aw.T @ bw
                    )
            rad = np.minimum(t_t, 1.0 - t_t)
            zn = np.linalg.norm(z_out, axis=1)
            z_out *= np.where(
                zn > 0.98 * rad, 0.98 * rad / np.maximum(zn, 1e-12), 1.0
            )[:, None]
            return np.column_stack((np.clip(t_t, 1e-4, 1.0 - 1e-4), z_out)), cnt_ok

        all_ids = np.arange(n, dtype=np.int32)
        pts_est, cnt1 = triangulate_from_anchors(anc_ids, anc_pts, all_ids)

        good_pool = np.flatnonzero((cnt1 >= 6) & (t_hat >= 0.15) & (t_hat <= 0.85))
        if len(good_pool) >= 24:
            sec_ids = rng_a.choice(
                good_pool, size=min(64, len(good_pool)), replace=False
            )
            sec_all_ids = np.unique(np.r_[anc_ids, sec_ids])
            pts_map = pts_est.copy()
            pts_map[anc_ids] = anc_pts
            need = np.flatnonzero(cnt1 < 8)
            if len(need):
                pts_fix, cnt2 = triangulate_from_anchors(
                    sec_all_ids, pts_map[sec_all_ids], need
                )
                improved = cnt2 > cnt1[need]
                pts_est[need[improved]] = pts_fix[improved]
            pts_est[anc_ids] = anc_pts

        return pts_est

    def compute_spectrum_batched(
        self,
        pts_mink: np.ndarray,
        q_use: float,
        beta_score: float,
        frequencies: np.ndarray = DEFAULT_FREQUENCIES,
        do_scan: bool = True,
    ) -> dict:
        cp = self._cp
        n = self.n
        d_pts = cp.asarray(pts_mink, dtype=cp.float64, order="C")
        d_re = cp.empty(n, dtype=cp.float64)
        d_im = cp.empty(n, dtype=cp.float64)
        self._k["spin2"](
            ((n + 255) // 256,),
            (256,),
            (
                d_pts,
                self.fwd_bits,
                self.bwd_bits,
                d_re,
                d_im,
                np.int32(n),
                np.int32(self.n_words),
                np.float64(beta_score),
                np.float64(0.05),
            ),
        )
        q_vec = d_re.get() + 1j * d_im.get()

        u0, v0, y0 = minkowski_to_background_chart(pts_mink, q_use)
        r2 = np.sum(y0**2, axis=1)
        arg1 = 1.0 - (u0 / 0.38) ** 2
        arg2 = 1.0 - ((v0 - 0.5) / 0.38) ** 2
        arg3 = 1.0 - r2 / 0.12
        valid = (arg1 > 0.0) & (arg2 > 0.0) & (arg3 > 0.0)
        win = np.zeros(n, dtype=np.float64)
        win[valid] = np.exp(
            (1.0 - 1.0 / arg1[valid])
            + (1.0 - 1.0 / arg2[valid])
            + (1.0 - 1.0 / arg3[valid])
        )
        f_u = 1.0 / (np.cos(np.sqrt(q_use) * u0) ** 2) if q_use > 0.0 else np.ones(n)
        med_q = float(np.median(np.abs(q_vec[valid]))) if np.any(valid) else 1.0
        cap = max(8.0 * med_q, 1e-12)
        q_abs = np.abs(q_vec)
        q_rob = np.where(q_abs > cap, q_vec * (cap / np.maximum(q_abs, 1e-30)), q_vec)

        act = np.flatnonzero(valid)
        w_act = win[act]
        u_act = u0[act]
        fq_act = f_u[act] * q_rob[act]

        # Weighted quadratic detrending in u eliminates smooth non-oscillatory shear
        basis = np.column_stack((np.ones_like(u_act), u_act, u_act**2))
        wb = basis * w_act[:, None]
        coef, _, _, _ = np.linalg.lstsq(wb, w_act * fq_act, rcond=None)
        z_act_np = w_act * (fq_act - basis @ coef)
        shot_sd = float(np.sqrt(np.sum(np.abs(z_act_np) ** 2)))

        z_act = cp.asarray(z_act_np, dtype=cp.complex128)
        freqs_gpu = cp.asarray(frequencies, dtype=cp.float64)

        u_rows = [u_act]
        if do_scan:
            pts_act = pts_mink[act]
            q_eff = max(q_use, 0.5)
            step_ang = min(0.06, 2.0 / (q_eff * np.sqrt(n)))
            step_chirp = 2.0 / np.sqrt(n)
            angs = (-2.0 * step_ang, -step_ang, 0.0, step_ang, 2.0 * step_ang)
            chirps = (-step_chirp, 0.0, step_chirp)
            for dc in chirps:
                for dwy in angs:
                    for dwz in angs:
                        if dc == 0.0 and dwy == 0.0 and dwz == 0.0:
                            continue
                        p7 = np.array(
                            [0.5 * dc, 0.0, dwy, dwz, 0.0, 0.0, 0.5 * dc],
                            dtype=np.float64,
                        )
                        warped = apply_g7(pts_act, p7, reflect=False)
                        uw, _, _ = minkowski_to_background_chart(warped, q_use)
                        u_rows.append(uw)

        u_mat_gpu = cp.asarray(np.vstack(u_rows), dtype=cp.float64)
        best_mle_z, best_mle_f = 0.0, float(frequencies[0])
        best_scan_z, best_scan_f = 0.0, float(frequencies[0])
        g_tot = u_mat_gpu.shape[0]
        for g0 in range(0, g_tot, 16):
            u_sub = u_mat_gpu[g0 : g0 + 16]
            phase = cp.exp(-1j * (u_sub[:, :, None] * freqs_gpu[None, None, :]))
            sp_pos = cp.abs(cp.einsum("m,bmf->bf", z_act, phase))
            sp_neg = cp.abs(cp.einsum("m,bmf->bf", z_act, cp.conj(phase)))
            amp = cp.maximum(sp_pos, sp_neg) / max(shot_sd, 1e-30)
            amp_np = amp.get()
            for bi in range(amp_np.shape[0]):
                pk = int(np.argmax(amp_np[bi]))
                zv, fv = float(amp_np[bi, pk]), float(frequencies[pk])
                if g0 + bi == 0:
                    best_mle_z, best_mle_f = zv, fv
                if zv > best_scan_z:
                    best_scan_z, best_scan_f = zv, fv

        return {
            "z_mle": best_mle_z,
            "f_mle": best_mle_f,
            "z_scan": best_scan_z,
            "f_scan": best_scan_f,
        }

    def polish_strict_feasible(
        self,
        x_flat: np.ndarray,
        maxiter_primary: int = 1200,
        tip_weight: float = 50.0,
    ) -> tuple[np.ndarray, int]:
        """Project onto strict causal realization (v = 0) via positive micro-margins."""
        x = x_flat
        vh = 1
        for m_eps, mit in (
            (1.5e-6, maxiter_primary),
            (1.5e-7, 800),
            (1.5e-8, 800),
        ):
            res = minimize(
                lambda z, m=m_eps: self.hinge_val_grad(
                    z, margin=m, tip_weight=tip_weight
                )[:2],
                x,
                jac=True,
                method="L-BFGS-B",
                options={"maxiter": mit, "ftol": 0.0, "gtol": 1e-13, "maxcor": 40},
            )
            x = res.x
            _, _, vh = self.hinge_val_grad(x, 0.0, tip_weight)
            if vh == 0 or vh > 50:
                break
        pts = contract_inside_diamond(x.reshape(self.n, 4), min_tip=1.5e-4)
        x_out = pts.ravel()
        _, _, vh_out = self.hinge_val_grad(x_out, 0.0, tip_weight)
        return x_out, int(vh_out)

    def quad_free_ochiai_init(self, seed: int) -> np.ndarray:
        """Metric-free 3D cone-overlap init with (Y1, Y2) de-quadrupoling."""
        cp = self._cp
        n = self.n
        n_words = self.n_words
        p, f = self.get_pf()
        p_cnt = np.maximum(p * n, 1.0)
        f_cnt = np.maximum(f * n, 1.0)

        ranks = np.argsort(np.argsort(p - f)).astype(np.float64)
        t_rank = 0.03 + 0.94 * (ranks + 0.5) / n
        rad_env = np.minimum(t_rank, 1.0 - t_rank)

        rng = np.random.default_rng(seed)
        mid_pool = np.flatnonzero((t_rank >= 0.20) & (t_rank <= 0.80))
        if len(mid_pool) < 16:
            mid_pool = np.arange(n, dtype=np.int64)
        m = min(512, len(mid_pool))
        land = rng.choice(mid_pool, size=m, replace=False).astype(np.int32)

        d_all = cp.arange(n, dtype=cp.int32)
        d_land = cp.asarray(land, dtype=cp.int32)
        d_pp = cp.empty(n * m, dtype=cp.int32)
        d_ff = cp.empty(n * m, dtype=cp.int32)
        self._k["overlap"](
            ((n * m + 255) // 256,),
            (256,),
            (
                self.fwd_bits,
                self.bwd_bits,
                d_all,
                d_land,
                d_pp,
                d_ff,
                np.int32(n),
                np.int32(m),
                np.int32(n_words),
            ),
        )
        pp_all = d_pp.get().reshape(n, m).astype(np.float64)
        ff_all = d_ff.get().reshape(n, m).astype(np.float64)

        pl = p_cnt[land]
        fl = f_cnt[land]
        wp = p_cnt[:, None] / (p_cnt[:, None] + f_cnt[:, None])
        s_all = wp * (pp_all / np.sqrt(p_cnt[:, None] * pl[None, :])) + (1.0 - wp) * (
            ff_all / np.sqrt(f_cnt[:, None] * fl[None, :])
        )

        p25 = np.maximum(p, 0.0) ** 0.25
        f25 = np.maximum(f, 0.0) ** 0.25
        b0 = np.column_stack(
            (
                np.ones(n),
                t_rank,
                t_rank**2,
                t_rank**3,
                p25,
                f25,
                p25**2,
                f25**2,
                p25 * f25,
            )
        )
        qb0, _ = np.linalg.qr(b0)
        r1 = s_all - qb0 @ (qb0.T @ s_all)

        _, vc1 = np.linalg.eigh(r1.T @ r1)
        y12 = r1 @ vc1[:, -2:][:, ::-1]
        y12 /= np.maximum(np.std(y12, axis=0, keepdims=True), 1e-12)
        c0, c1 = y12[:, 0], y12[:, 1]

        b_full = np.column_stack(
            (
                b0,
                c0,
                c1,
                c0**2,
                c1**2,
                c0 * c1,
                c0 * t_rank,
                c1 * t_rank,
                (c0**2 + c1**2) * t_rank,
                c0**3,
                c1**3,
                (c0**2) * c1,
                c0 * (c1**2),
            )
        )
        qbf, _ = np.linalg.qr(b_full)
        r2 = s_all - qbf @ (qbf.T @ s_all)
        _, vc2 = np.linalg.eigh(r2.T @ r2)
        z_ax = r2 @ vc2[:, -1]
        z_ax /= max(float(np.std(z_ax)), 1e-12)

        z0 = np.column_stack((z_ax, c0, c1)) * (0.32 * rad_env)[:, None]
        zn = np.linalg.norm(z0, axis=1)
        z0 *= np.where(
            zn > 0.90 * rad_env, 0.90 * rad_env / np.maximum(zn, 1e-12), 1.0
        )[:, None]
        return np.column_stack((t_rank, z0))

    def tiny_ball_init(self, seed: int) -> np.ndarray:
        """Independent isotropic tiny 3D Gaussian ball around rank time."""
        n = self.n
        p, f = self.get_pf()
        ranks = np.argsort(np.argsort(p - f)).astype(np.float64)
        t_rank = 0.03 + 0.94 * (ranks + 0.5) / n
        rad_env = np.minimum(t_rank, 1.0 - t_rank)
        rng = np.random.default_rng(seed)
        z0 = rng.normal(scale=0.03, size=(n, 3)) * rad_env[:, None]
        zn = np.linalg.norm(z0, axis=1)
        z0 *= np.where(
            zn > 0.50 * rad_env, 0.50 * rad_env / np.maximum(zn, 1e-12), 1.0
        )[:, None]
        return np.column_stack((t_rank, z0))

    def relocate_residual_points(
        self, pts_in: np.ndarray, seed: int
    ) -> tuple[np.ndarray, int]:
        """Relocate isolated rim-trapped points via outer null-corner anchors."""
        cp = self._cp
        n = self.n
        pts = contract_inside_diamond(pts_in, min_tip=2.0e-4)
        _, _, vh0 = self.hinge_val_grad(pts.ravel(), 0.0, 0.0)
        if vh0 == 0 or vh0 > 64:
            return pts, int(vh0)

        vi = self._d_viol.get()
        seed_rows = np.flatnonzero(vi > 0)
        if len(seed_rows) == 0:
            return pts, 0

        d_sr = cp.asarray(seed_rows, dtype=cp.int32)
        d_all = cp.arange(n, dtype=cp.int32)
        m = len(seed_rows)
        of = cp.empty(m * n, dtype=cp.uint8)
        obs_w = np.int32(self.n_words)
        self._k["ord"](
            ((m * n + 255) // 256,),
            (256,),
            (self.fwd_bits, d_sr, d_all, of, np.int32(m), np.int32(n), obs_w),
        )
        fw_sr = of.get().reshape(m, n).astype(bool)

        involved: set[int] = {int(r) for r in seed_rows}
        for k, ri in enumerate(seed_rows):
            dt = pts[:, 0] - pts[ri, 0]
            r = np.linalg.norm(pts[:, 1:] - pts[ri, 1:], axis=1)
            s = np.where(fw_sr[k], 1.0, -1.0)
            for c in np.flatnonzero((np.arange(n) != ri) & (s * (dt - r) <= 0.0)):
                involved.add(int(c))

        active = sorted(involved)
        if len(active) > 128:
            return pts, int(vh0)

        ma = len(active)
        d_ac = cp.asarray(active, dtype=cp.int32)
        ofa = cp.empty(ma * n, dtype=cp.uint8)
        oba = cp.empty(ma * n, dtype=cp.uint8)
        self._k["ord"](
            ((ma * n + 255) // 256,),
            (256,),
            (self.fwd_bits, d_ac, d_all, ofa, np.int32(ma), np.int32(n), obs_w),
        )
        self._k["ord"](
            ((ma * n + 255) // 256,),
            (256,),
            (self.bwd_bits, d_ac, d_all, oba, np.int32(ma), np.int32(n), obs_w),
        )
        fw_ac = ofa.get().reshape(ma, n).astype(bool)
        bw_ac = oba.get().reshape(ma, n).astype(bool)

        def _pt_viols(z4: np.ndarray, idx: int, fw_r: np.ndarray, bw_r: np.ndarray):
            dt = pts[:, 0] - z4[0]
            r = np.linalg.norm(pts[:, 1:] - z4[1:], axis=1)
            r0 = float(np.linalg.norm(z4[1:]))
            if z4[0] - r0 <= 5.0e-5 or (1.0 - z4[0]) - r0 <= 5.0e-5:
                return n
            sf = np.where(fw_r, 1.0, -1.0)
            sb = np.where(bw_r, 1.0, -1.0)
            bad = (np.arange(n) != idx) & (
                (sf * (dt - r) <= 0.0) | (sb * (-dt - r) <= 0.0)
            )
            return int(np.count_nonzero(bad))

        def _pt_obj(z4: np.ndarray, idx: int, fw_r: np.ndarray, bw_r: np.ndarray):
            ti, xi, yi, zi = z4[0], z4[1], z4[2], z4[3]
            dt = pts[:, 0] - ti
            dx, dy, dz = pts[:, 1] - xi, pts[:, 2] - yi, pts[:, 3] - zi
            r = np.sqrt(dx * dx + dy * dy + dz * dz + 1e-30)
            sf = np.where(fw_r, 1.0, -1.0)
            sb = np.where(bw_r, 1.0, -1.0)
            vf = np.maximum(0.0, 1.0e-7 - sf * (dt - r))
            vb = np.maximum(0.0, 1.0e-7 - sb * (-dt - r))
            vf[idx] = 0.0
            vb[idx] = 0.0
            loss = 0.5 * float(np.sum(vf * vf + vb * vb))
            svf, svb = sf * vf, sb * vb
            gt = float(np.sum(svf - svb))
            cf = -(svf + svb) / r
            gx = float(np.sum(cf * dx))
            gy = float(np.sum(cf * dy))
            gz = float(np.sum(cf * dz))
            r0 = np.sqrt(xi * xi + yi * yi + zi * zi + 1e-30)
            for sgn, val in ((-1.0, ti - r0), (1.0, (1.0 - ti) - r0)):
                vw = max(0.0, 1.0e-4 - val)
                if vw > 0.0:
                    loss += 25.0 * vw * vw
                    gt += sgn * 50.0 * vw
                    cw = 50.0 * vw / r0
                    gx += cw * xi
                    gy += cw * yi
                    gz += cw * zi
            return loss, np.array([gt, gx, gy, gz], dtype=np.float64)

        for sweep in range(3):
            for k, idx in enumerate(active):
                fw_r, bw_r = fw_ac[k], bw_ac[k]
                cur_v = _pt_viols(pts[idx], idx, fw_r, bw_r)
                if cur_v == 0:
                    continue
                cands = [pts[idx].copy()]
                rng_c = np.random.default_rng(seed + 1009 * idx + sweep)
                f_all = [int(j) for j in np.flatnonzero(fw_r) if int(j) != idx]
                b_all = [int(j) for j in np.flatnonzero(bw_r) if int(j) != idx]
                if f_all and b_all:
                    jp = f_all[int(np.argmin(pts[f_all, 0]))]
                    jm = b_all[int(np.argmax(pts[b_all, 0]))]
                    cands.append(0.5 * (pts[jm] + pts[jp]))
                if f_all:
                    jp = f_all[int(np.argmin(pts[f_all, 0]))]
                    tj, xj = float(pts[jp, 0]), pts[jp, 1:]
                    rj = max(float(np.linalg.norm(xj)), 1e-12)
                    uj = xj / rj
                    ah0 = 0.5 * (tj + rj)
                    for ec in (2e-4, 8e-4, 3e-3, 1e-2):
                        if ah0 > 3.0 * ec:
                            cands.append(np.r_[ah0 - ec, (ah0 - 2.5 * ec) * uj])
                        for _ in range(4):
                            up = uj + rng_c.normal(scale=0.06, size=3)
                            up /= np.linalg.norm(up)
                            ah = 0.5 * (tj + float(np.dot(xj, up)))
                            if ah > 3.0 * ec:
                                cands.append(np.r_[ah - ec, (ah - 2.5 * ec) * up])
                if b_all:
                    jm = b_all[int(np.argmax(pts[b_all, 0]))]
                    tj, xj = float(pts[jm, 0]), pts[jm, 1:]
                    rj = max(float(np.linalg.norm(xj)), 1e-12)
                    uj = xj / rj
                    sh0 = 0.5 * ((1.0 - tj) + rj)
                    for ec in (2e-4, 8e-4, 3e-3, 1e-2):
                        if sh0 > 3.0 * ec:
                            cands.append(
                                np.r_[1.0 - sh0 + ec, (sh0 - 2.5 * ec) * uj]
                            )
                        for _ in range(4):
                            up = uj + rng_c.normal(scale=0.06, size=3)
                            up /= np.linalg.norm(up)
                            sh = 0.5 * ((1.0 - tj) + float(np.dot(xj, up)))
                            if sh > 3.0 * ec:
                                cands.append(
                                    np.r_[1.0 - sh + ec, (sh - 2.5 * ec) * up]
                                )

                best_x4 = pts[idx].copy()
                best_v = cur_v
                for c4 in cands:
                    vc = _pt_viols(c4, idx, fw_r, bw_r)
                    if vc < best_v:
                        best_v, best_x4 = vc, c4.copy()
                        if best_v == 0:
                            break
                    r1 = minimize(
                        lambda z, ii=idx, fr=fw_r, br=bw_r: _pt_obj(z, ii, fr, br),
                        c4,
                        jac=True,
                        method="L-BFGS-B",
                        options={"maxiter": 80, "ftol": 0.0, "gtol": 1e-13},
                    )
                    vr = _pt_viols(r1.x, idx, fw_r, bw_r)
                    if vr < best_v:
                        best_v, best_x4 = vr, r1.x.copy()
                        if best_v == 0:
                            break
                pts[idx] = best_x4

        pts = contract_inside_diamond(pts, min_tip=1.5e-4)
        _, _, vh_end = self.hinge_val_grad(pts.ravel(), 0.0, 50.0)
        return pts, int(vh_end)

    def untangle_skeleton(self, obs_seed: int) -> tuple[int, np.ndarray, int]:
        """20/24-restart untangler with N^2-scaled log-barrier ramp + hybrid polish."""
        n = self.n
        c_top = float(np.clip(0.05 * n, 200.0, 600.0))
        b_cap = max(6400.0, 0.0004 * float(n) * float(n))
        extra_tail = tuple(
            b for b in (1600.0, 6400.0, 25600.0, 102400.0) if c_top < b <= b_cap
        )
        max_att = 24 if n <= 4096 else 20
        best_skel = None
        used_attempts = 0
        for attempt in range(max_att):
            used_attempts = attempt + 1
            a_seed = obs_seed + 100_003 * attempt
            if n >= 8192:
                if attempt == 0 or (attempt >= 2 and attempt % 2 == 0):
                    v0 = self.blind_volume_init(seed=a_seed)
                    betas_0: tuple[float, ...] = (6.0, 25.0, 100.0, c_top)
                elif attempt in (1, 5):
                    v0 = self.quad_free_ochiai_init(seed=a_seed)
                    betas_0 = (6.0, 25.0, 100.0, c_top)
                else:
                    v0 = self.tiny_ball_init(seed=a_seed)
                    betas_0 = (2.5, 8.0, 30.0, 100.0, c_top)
            else:
                if attempt == 0:
                    v0 = self.quad_free_ochiai_init(seed=a_seed)
                    betas_0 = (6.0, 25.0, 100.0, c_top)
                elif attempt in (1, 4, 8):
                    v0 = self.blind_volume_init(seed=a_seed)
                    betas_0 = (6.0, 25.0, 100.0, c_top)
                else:
                    v0 = self.tiny_ball_init(seed=a_seed)
                    betas_0 = (2.5, 8.0, 30.0, 100.0, c_top)

            rng_j = np.random.default_rng(a_seed + 7919)
            v0 = v0 + rng_j.normal(scale=1e-5, size=v0.shape)
            v0[:, 0] = np.clip(v0[:, 0], 2.0e-4, 1.0 - 2.0e-4)
            rad = np.minimum(v0[:, 0], 1.0 - v0[:, 0])
            rn = np.linalg.norm(v0[:, 1:], axis=1)
            v0[:, 1:] *= np.where(
                rn > 0.98 * rad, 0.98 * rad / np.maximum(rn, 1e-12), 1.0
            )[:, None]

            x_try = v0.astype(np.float64).ravel()
            for beta in betas_0:
                res = minimize(
                    lambda z, b=beta: self.hardtip_val_grad(
                        z, beta=b, tip_wall=max(20.0 * b, 500.0)
                    ),
                    x_try,
                    jac=True,
                    method="L-BFGS-B",
                    options={
                        "maxiter": 220,
                        "ftol": 1e-14,
                        "gtol": 1e-9,
                        "maxcor": 40,
                    },
                )
                x_try = res.x

            # Primary fast path preserves smooth c_top phase regularity
            x_best_att, v_h = self.polish_strict_feasible(
                x_try, maxiter_primary=1200
            )
            if v_h > 0:
                b_last = c_top
                for beta in extra_tail:
                    b_last = beta
                    res = minimize(
                        lambda z, b=beta: self.hardtip_val_grad(
                            z, beta=b, tip_wall=max(20.0 * b, 500.0)
                        ),
                        x_try,
                        jac=True,
                        method="L-BFGS-B",
                        options={
                            "maxiter": 200,
                            "ftol": 1e-14,
                            "gtol": 1e-9,
                            "maxcor": 40,
                        },
                    )
                    x_try = res.x
                    _, _, v_bar = self.hinge_val_grad(x_try, 0.0, 50.0)
                    if v_bar == 0:
                        break
                    if beta == 1600.0 and v_bar > max(1500, n):
                        break

                pts_bar = contract_inside_diamond(
                    x_try.reshape(n, 4), min_tip=1.5e-4
                )
                _, _, v_b = self.hinge_val_grad(pts_bar.ravel(), 0.0, 50.0)
                if v_b < v_h:
                    v_h = int(v_b)
                    x_best_att = pts_bar.ravel()

                if 0 < v_h <= 64:
                    pts_rel, v_rel = self.relocate_residual_points(
                        pts_bar, seed=a_seed
                    )
                    if v_rel < v_h:
                        v_h = v_rel
                        x_best_att = pts_rel.ravel()

                if 0 < v_h <= 100:
                    x_sh = x_try.copy()
                    for gam in (1.0e4, 3.0e5, 1.0e7, 3.0e8):
                        def _hyb(z, gm=gam, bl=b_last):
                            lt, gt = self.hardtip_val_grad(z, bl, 20.0 * bl)
                            lh, gh, _ = self.hinge_val_grad(z, 2.0e-6, 0.0)
                            return lt + gm * lh, gt + gm * gh

                        res_hyb = minimize(
                            _hyb,
                            x_sh,
                            jac=True,
                            method="L-BFGS-B",
                            options={
                                "maxiter": 250,
                                "ftol": 0.0,
                                "gtol": 1e-11,
                                "maxcor": 40,
                            },
                        )
                        x_sh = res_hyb.x
                        pts_sh = contract_inside_diamond(
                            x_sh.reshape(n, 4), min_tip=1.5e-4
                        )
                        _, _, v_sh = self.hinge_val_grad(pts_sh.ravel(), 0.0, 50.0)
                        if v_sh < v_h:
                            v_h = int(v_sh)
                            x_best_att = pts_sh.ravel()
                        if v_h == 0:
                            break

            if best_skel is None or v_h < best_skel[0]:
                best_skel = (int(v_h), x_best_att)
            if v_h == 0:
                break
        return int(best_skel[0]), best_skel[1], used_attempts

    def refine_and_score(
        self, obs_seed: int, frequencies: np.ndarray = DEFAULT_FREQUENCIES
    ) -> dict:
        t0 = time.perf_counter()
        n = self.n
        v_skel, x, _ = self.untangle_skeleton(obs_seed)
        pts_a, q_mle0, _ = fix_conformal_gauge_and_q_blind(x.reshape(n, 4))
        if v_skel == 0:
            _, _, va0 = self.hinge_val_grad(pts_a.ravel(), 0.0, 50.0)
            if va0 > 0:
                x_fix, _ = self.polish_strict_feasible(
                    pts_a.ravel(), maxiter_primary=300
                )
                pts_a = x_fix.reshape(n, 4)
        pts_safe = pts_a.copy()

        used_qlock = False
        q_curr = q_mle0
        if q_mle0 > 2.2:
            used_qlock = True
            p_obs, f_obs = self.get_pf()
            for _pass in range(2):
                x = pts_a.astype(np.float64).ravel()
                for lam_pf, mit in ((0.35, 180), (0.03, 180)):
                    def obj_l(z, lp=lam_pf, qf=q_curr):
                        lh, gh, _ = self.hinge_val_grad(
                            z, margin=0.0, tip_weight=50.0
                        )
                        lpf, gpf, _ = pf_volume_loss_grad_xq(z, qf, p_obs, f_obs)
                        return lh + lp * lpf, gh + lp * gpf

                    res_l = minimize(
                        obj_l,
                        x,
                        jac=True,
                        method="L-BFGS-B",
                        options={
                            "maxiter": mit,
                            "ftol": 1e-15,
                            "gtol": 1e-12,
                            "maxcor": 40,
                        },
                    )
                    x = res_l.x
                x, v_p = self.polish_strict_feasible(x, maxiter_primary=700)
                if v_p == 0 or v_skel > 0:
                    pts_cand, q_cand, _ = fix_conformal_gauge_and_q_blind(
                        x.reshape(n, 4)
                    )
                    if v_p == 0:
                        _, _, vc = self.hinge_val_grad(pts_cand.ravel(), 0.0, 50.0)
                        if vc > 0:
                            xc, vc = self.polish_strict_feasible(
                                pts_cand.ravel(), maxiter_primary=300
                            )
                            pts_cand = xc.reshape(n, 4)
                        if vc == 0:
                            pts_a, q_curr = pts_cand, q_cand
                            pts_safe = pts_a.copy()
                        else:
                            pts_a = pts_safe.copy()
                            break
                    else:
                        pts_a, q_curr = pts_cand, q_cand
                else:
                    pts_a = pts_safe.copy()
                    break

        x = pts_a.astype(np.float64).ravel()
        res_m = minimize(
            lambda z: self.hinge_val_grad(z, margin=0.25 / n, tip_weight=50.0)[:2],
            x,
            jac=True,
            method="L-BFGS-B",
            options={"maxiter": 250, "ftol": 1e-15, "gtol": 1e-12, "maxcor": 40},
        )
        x = res_m.x
        _, _, viols = self.hinge_val_grad(x, 0.0, 50.0)
        if viols > 0:
            x, viols = self.polish_strict_feasible(x, maxiter_primary=800)
            if viols > 0 and v_skel == 0:
                x = pts_safe.astype(np.float64).ravel()
                _, _, viols = self.hinge_val_grad(x, 0.0, 50.0)

        pts_blind, q_hat, _ = fix_conformal_gauge_and_q_blind(x.reshape(n, 4))
        _, _, viols = self.hinge_val_grad(pts_blind.ravel(), 0.0, 50.0)
        if viols > 0 and v_skel == 0:
            xb, viols = self.polish_strict_feasible(
                pts_blind.ravel(), maxiter_primary=300
            )
            pts_blind = xb.reshape(n, 4)
            if viols > 0:
                pts_blind = pts_safe.copy()
                _, _, viols = self.hinge_val_grad(pts_blind.ravel(), 0.0, 50.0)

        rm = float(
            np.min(pts_blind[:, 0] - np.linalg.norm(pts_blind[:, 1:], axis=1))
        )
        rp = float(
            np.min((1.0 - pts_blind[:, 0]) - np.linalg.norm(pts_blind[:, 1:], axis=1))
        )
        sp = self.compute_spectrum_batched(
            pts_blind,
            q_hat,
            beta_score=0.5 * n,
            frequencies=frequencies,
            do_scan=True,
        )
        return {
            "pts_blind": pts_blind,
            "q_hat": q_hat,
            "q_mle0": q_mle0,
            "used_qlock": used_qlock,
            "viols": int(viols),
            "tip_min": (rm, rp),
            "z_mle": sp["z_mle"],
            "f_mle": sp["f_mle"],
            "z_scan": sp["z_scan"],
            "f_scan": sp["f_scan"],
            "elapsed": time.perf_counter() - t0,
        }


def observe_cone(
    order_query,
    n: int,
    obs_seed: int,
    frequencies: np.ndarray = DEFAULT_FREQUENCIES,
) -> dict:
    """Clean-room entry point: observe causal order via strict ``order_query`` only."""
    fwd_bits, bwd_bits = bitpack_from_query(order_query, n)
    obs = BlindConeObserver(fwd_bits, bwd_bits, n)
    return obs.refine_and_score(obs_seed=obs_seed, frequencies=frequencies)
