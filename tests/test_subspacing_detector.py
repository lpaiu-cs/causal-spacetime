"""Independent small checks for the exploratory detector (not detection power)."""

import ast
import importlib
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments" / "exploratory"))
from subspacing_observer import (  # noqa: E402
    FUTURE,
    PAST,
    BackgroundModel,
    Calibration,
    _interval_dq,
    anchor_theta_jacobian,
    bump_window,
    calibrate,
    calibrate_progressive,
    flat_gram_initialization,
    neyman_orthogonalize,
    observe,
    order_counts,
    select_anchors,
    spectrum,
    tangent_project,
    triangulate,
)
from subspacing_wave_sim import OrderOracle, WaveGeometry  # noqa: E402


def anchors():
    early = np.array(
        [
            [-0.25, 0.25, 0.12, 0],
            [-0.18, 0.22, -0.06, 0.12],
            [-0.29, 0.34, -0.10, -0.07],
            [-0.12, 0.31, 0.08, -0.09],
            [-0.32, 0.20, -0.02, 0.06],
        ]
    )
    late = np.array(
        [
            [0.24, 0.76, 0.10, 0.03],
            [0.17, 0.79, -0.12, 0.06],
            [0.31, 0.68, 0.04, -0.13],
            [0.12, 0.72, -0.07, -0.05],
            [0.28, 0.84, 0.03, 0.11],
        ]
    )
    return early, late


def test_blindness():
    source = (ROOT / "experiments/exploratory/subspacing_observer.py").read_text()
    tree = ast.parse(source)
    imports = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            imports.extend(a.name for a in node.names)
        if isinstance(node, ast.ImportFrom):
            imports.append(node.module or "")
    assert all(
        "wave_sim" not in name and "positive_control" not in name for name in imports
    )
    assert "importlib" not in source and "__import__" not in source
    assert "a_X" not in [
        node.id for node in ast.walk(tree) if isinstance(node, ast.Name)
    ]


@pytest.mark.parametrize("q", [0, 0.25, 1, 4])
def test_background_population_and_jacobian(q):
    early, late = anchors()
    points = np.array([[-0.05, 0.44, 0.03, -0.04], [0.06, 0.55, -0.06, 0.03]])
    model, geometry = BackgroundModel(q), WaveGeometry(q)
    actual, jac = model.moments(points, early, late, True)
    truth = geometry.population(points, early, late)
    assert np.max(abs(actual - truth)) < 1e-12
    for j in range(4):
        delta = np.zeros_like(points)
        delta[:, j] = 1e-6
        fd = (
            model.moments(points + delta, early, late)
            - model.moments(points - delta, early, late)
        ) / 2e-6
        assert np.max(abs(fd - jac[:, :, j])) < 1e-7
    calibration = Calibration(q, early, late, 0, 0, 0)
    recovered, residual, _ = triangulate(actual, calibration, iterations=10)
    assert np.max(abs(recovered - points)) < 1e-9
    assert np.max(abs(residual)) < 1e-12


def test_wave_fixture_agreement():
    path = str(ROOT / "experiments/positive_control")
    sys.path.insert(0, path)
    try:
        fixture_class = importlib.import_module(
            "order_wave_null_coordinate"
        ).WaveFixture
        for q in (0.05, 1, 4):
            geometry = WaveGeometry(q, "circular_wave", 1 / 128)
            fixture = fixture_class(q, 128, tighter=True)
            u = np.linspace(-0.49, 0.45, 33)
            assert (
                np.max(abs(geometry.matrix(-0.5, u) - fixture.matrix(-0.5, u))) < 1e-11
            )
            expected = fixture.sol.sol(u)[0]
            assert np.max(abs(geometry.primitive(u) - expected)) < 1e-12
            assert (
                abs(
                    geometry.volume
                    - geometry.volume_factor * np.pi * fixture.segment(-0.5, 0.5, 2)[0]
                )
                < 1e-11
            )
    finally:
        sys.path.remove(path)


@pytest.mark.parametrize("mode", ["background", "circular_wave"])
def test_physical_volume_sprinkling(mode):
    geometry = WaveGeometry(4, mode, 1 / 32)
    points = geometry.sprinkle(16000, np.random.default_rng(14))
    u, v, y = points[:, 0], points[:, 1], points[:, 2:]
    li, ri = (
        np.linalg.inv(geometry.matrix(-0.5, u)),
        np.linalg.inv(geometry.matrix(u, 0.5)),
    )
    lower = 0.5 * np.einsum("ni,nij,nj->n", y, li, y)
    upper = 1 - 0.5 * np.einsum("ni,nij,nj->n", y, ri, y)
    assert np.all((v > lower) & (v < upper))
    # Rosenblatt probability transforms must be independent uniforms.
    s = 0.5 * np.einsum("ni,nij,nj->n", y, li + ri, y)
    uniforms = np.column_stack(
        (
            geometry.cdf(u) / geometry.cdf.prefix[-1],
            2 * s - s * s,
            (v - lower) / (upper - lower),
        )
    )
    assert np.max(abs(uniforms.mean(axis=0) - 0.5)) < 0.009
    assert np.max(abs((uniforms**2).mean(axis=0) - 1 / 3)) < 0.009
    assert np.max(abs(np.corrcoef(uniforms.T) - np.eye(3))) < 0.025
    assert abs(np.corrcoef(u[:-1], u[1:])[0, 1]) < 0.025
    # Independent Cartesian midpoint cubature of a(u)^2*dv*dy integrates
    # the conditional radial measure: E[s]=1/3, not the ellipse-uniform 1/2.
    assert abs(s.mean() - 1 / 3) < 0.009
    if mode == "background":
        assert abs(geometry.volume - np.pi * BackgroundModel(4).gamma) < 1e-12


def test_flat_gram_and_joint_population_recovery():
    early, late = anchors()
    points = np.vstack((early, late))
    for q in (0, 1, 4):
        model = BackgroundModel(q)
        pf = np.column_stack(
            (model.interval(PAST, points), model.interval(points, FUTURE))
        )
        cross = model.interval(early[:, None], late[None])
        if q == 0:
            t, spatial = flat_gram_initialization(pf, cross)
            expected_t = (points[:, 0] + points[:, 1] + 0.5) / 2
            true_spatial = np.column_stack(
                ((points[:, 0] - points[:, 1] + 0.5) / 2, points[:, 2:] / np.sqrt(2))
            )
            assert np.max(abs(t - expected_t)) < 1e-12
            assert (
                np.max(abs(spatial @ spatial.T - true_spatial @ true_spatial.T)) < 1e-9
            )
        fit = calibrate(pf, cross, q=None, max_nfev=250)
        assert fit.rms < 1e-10
        assert abs(fit.q - q) < 2e-5
        assert fit.early[0, 2] > 0 and abs(fit.early[0, 3]) < 1e-14
        assert fit.early[1, 3] > 0


def test_nonzero_wave_signal_and_tangent_projection():
    early, late = anchors()
    q, lam = 1, 1 / 64
    geometry = WaveGeometry(q, "circular_wave", lam)
    rng = np.random.default_rng(28)
    points = np.column_stack(
        (
            rng.uniform(-0.08, 0.08, 192),
            rng.uniform(0.42, 0.58, 192),
            rng.uniform(-0.04, 0.04, (192, 2)),
        )
    )
    model = BackgroundModel(q)
    mask = np.all(model.moments(points, early, late) > 1e-5, axis=1)
    points = points[mask]
    mu = geometry.population(points, early, late, 128)
    calibration = Calibration(q, early, late, 0, 0, 0)
    recovered, residual, jac = triangulate(mu, calibration, initial=points)
    projected = tangent_project(residual, jac)
    assert np.max(abs(np.einsum("nki,nk->ni", jac, projected))) < 1e-14
    result = spectrum(recovered, residual, jac, calibration, np.arange(32, 129, 4))
    assert abs(result["score"][8]) / lam**2 > 1e-3
    orth, _ = neyman_orthogonalize(recovered, residual, jac, calibration, free_q=True)
    corrected = spectrum(recovered, orth, jac, calibration, np.arange(32, 129, 4))
    assert corrected["amplitude"][8] / lam**2 > 1e-3
    assert corrected["amplitude"][8] > 0.9 * result["amplitude"][8]
    assert corrected["peak_frequency"] == 64


@pytest.mark.parametrize("free_q", [False, True])
@pytest.mark.parametrize("q", [0, 1e-6, 1, 4])
def test_anchor_theta_differential(q, free_q):
    early, late = anchors()
    points = np.array([[-0.05, 0.44, 0.03, -0.04], [0.06, 0.55, -0.06, 0.03]])
    model = BackgroundModel(q)
    derivative = anchor_theta_jacobian(model, points, early, late, free_q)
    stacked = np.vstack((early, late))
    for column, index in enumerate(np.flatnonzero(np.arange(stacked.size) != 3)):
        delta = np.zeros(stacked.size)
        delta[index] = 1e-6
        plus, minus = stacked + delta.reshape(-1, 4), stacked - delta.reshape(-1, 4)
        fd = (
            model.moments(points, plus[: len(early)], plus[len(early) :])
            - model.moments(points, minus[: len(early)], minus[len(early) :])
        ) / 2e-6
        assert np.max(abs(fd - derivative[..., column])) < 1e-7
    if free_q:
        low, high = max(0, q - 1e-6), q + 1e-6
        fd = (
            BackgroundModel(high).moments(points, early, late)
            - BackgroundModel(low).moments(points, early, late)
        ) / (high - low)
        assert np.max(abs(fd - derivative[..., -1])) < 1e-7


@pytest.mark.parametrize("free_q", [False, True])
def test_neyman_zero_and_linear_anchor_removal(free_q):
    early, late = anchors()
    rng = np.random.default_rng(162)
    points = rng.uniform(
        [-0.08, 0.42, -0.04, -0.04], [0.08, 0.58, 0.04, 0.04], (256, 4)
    )
    model = BackgroundModel(4)
    moments, jac = model.moments(points, early, late, True)
    calibration = Calibration(4, early, late, 0, 0, 0)
    zero, norm = neyman_orthogonalize(
        points, np.zeros_like(moments), jac, calibration, free_q
    )
    assert np.max(abs(zero)) < 1e-15 and norm == 0
    nuisance = anchor_theta_jacobian(model, points, early, late, free_q)
    planted = nuisance @ rng.normal(0, 1e-5, nuisance.shape[-1])
    corrected, _ = neyman_orthogonalize(points, planted, jac, calibration, free_q)
    assert np.max(abs(corrected)) < 1e-11
    result = spectrum(points, zero, jac, calibration, np.arange(24, 225, 4))
    assert result["shot_sd"] == result["c_ref_estimate"] == 0
    assert result["whitened_snr"] == 0
    assert np.all(np.isfinite(result["whitened_amplitude"]))
    assert np.all(np.isfinite(result["whitened_sigma_bg"]))
    result = spectrum(points, planted, jac, calibration, np.arange(24, 225, 4))
    np.testing.assert_allclose(
        result["whitened_amplitude"], result["amplitude"] / result["whitened_sigma_bg"]
    )
    assert result["shot_sd"] > 0


def test_shear_differential_and_compact_window():
    early, late = anchors()
    points = np.array([[-0.03, 0.46, 0.04, -0.02], [0.04, 0.54, -0.03, 0.02]])
    model = BackgroundModel(4)
    symbol = model.shear_response(points, early, late)
    endpoints = [(PAST, 1), (FUTURE, -1)]
    endpoints += [(a, 1) for a in early] + [(b, -1) for b in late]
    for channel, (anchor, sign) in enumerate(endpoints):
        first, second = (anchor, points) if sign == 1 else (points, anchor)
        dm = model.m(second[..., 0]) - model.m(first[..., 0])
        dy = second[..., 2:] - first[..., 2:]
        for beta in (1, 1j):
            tensor = np.array(
                [
                    [complex(beta).real, complex(beta).imag],
                    [complex(beta).imag, -complex(beta).real],
                ]
            )
            values = []
            for epsilon in (-1e-6, 1e-6):
                matrix = (
                    dm[:, None, None] * np.eye(2)
                    - sign
                    * epsilon
                    * tensor[None]
                    / np.cos(model.k * points[:, 0])[:, None, None] ** 2
                )
                kap = (
                    second[..., 1]
                    - first[..., 1]
                    - 0.5 * np.einsum("ni,nij,nj->n", dy, np.linalg.inv(matrix), dy)
                )
                values.append(
                    model.alpha(second[..., 0] - first[..., 0])
                    / model.gamma
                    * np.maximum(kap, 0) ** 2
                )
            np.testing.assert_allclose(
                (values[1] - values[0]) / 2e-6,
                (symbol[:, channel] * beta).real,
                atol=1e-8,
            )
    rng = np.random.default_rng(91)
    box = rng.uniform([-0.5, 0, -0.3, -0.3], [0.5, 1, 0.3, 0.3], (10000, 4))
    active = bump_window(box) > 0
    assert active.any()
    for q in (0, 0.25, 1, 4):
        model = BackgroundModel(q)
        assert np.all(model.interval(PAST, box[active]) > 0)
        assert np.all(model.interval(box[active], FUTURE) > 0)


def test_blind_split_protocol():
    pytest.importorskip("cupy")
    geometry = WaveGeometry(4)
    points = geometry.sprinkle(131072, np.random.default_rng(53), "gpu")
    oracle = OrderOracle(geometry, points, "gpu")
    ids = np.arange(len(points))
    result = observe(
        oracle.query,
        ids[:8192],
        ids[106496:],
        ids[8192:106496],
        np.arange(32, 193, 8),
        q=None,
        count_query=oracle.counts,
        max_probes=64,
    )
    assert 0 <= result["q_hat"] < np.pi**2
    assert result["accepted"] >= 8
    assert result["n_ref"] == len(ids[106496:])
    assert result["tangent_leakage"] < 1e-12
    with pytest.raises(ValueError, match="disjoint"):
        observe(oracle.query, ids[:50], ids[:20], ids[100:200], [64], q=4)


def test_cpu_counts_and_strict_boundary():
    geometry = WaveGeometry(1)
    points = geometry.sprinkle(128, np.random.default_rng(2))
    oracle = OrderOracle(geometry, points)
    order, reverse = oracle.query(np.arange(128), np.arange(128))
    assert np.array_equal(order.T, reverse)
    assert not np.diag(order).any()
    refs, probes = np.arange(20, 100), np.arange(100, 128)
    early, late = np.arange(5), np.arange(5, 10)
    counts = order_counts(oracle.query, refs, probes, early, late, tile=17)
    for j, x in enumerate(probes):
        expected = [np.mean(order[refs, x]), np.mean(order[x, refs])]
        expected.extend(np.mean(order[a, refs] & order[refs, x]) for a in early)
        expected.extend(np.mean(order[x, refs] & order[refs, b]) for b in late)
        np.testing.assert_allclose(counts[j], expected, atol=0, rtol=0)
    special = np.array([[0, 0.2, 0, 0], [0, 0.3, 0, 0], [0, 0.3, 0.1, 0]])
    fw, _ = OrderOracle(geometry, special).query(np.arange(3), np.arange(3))
    assert fw[0, 1] and not fw[0, 2]
    with pytest.raises(ValueError):
        order_counts(oracle.query, refs, refs)


def test_gpu_cpu_parity():
    cp = pytest.importorskip("cupy")
    if cp.cuda.runtime.getDeviceCount() == 0:
        pytest.skip("no CUDA device")
    geometry = WaveGeometry(4, "circular_wave", 1 / 96)
    points = geometry.sprinkle(512, np.random.default_rng(5))
    cpu, gpu = OrderOracle(geometry, points), OrderOracle(geometry, points, "gpu")
    ids = np.arange(len(points))
    expected, actual = cpu.query(ids, ids), gpu.query(ids, ids)
    assert all(np.array_equal(a, b) for a, b in zip(expected, actual, strict=True))
    refs, probes = np.arange(20, 400), np.arange(400, 512)
    a, b = np.arange(5), np.arange(5, 10)
    np.testing.assert_array_equal(
        gpu.counts(refs, probes, a, b), order_counts(cpu.query, refs, probes, a, b)
    )
    # Cross both the 8192-reference and 4096-probe tile boundaries.
    tiled_points = geometry.sprinkle(12320, np.random.default_rng(51))
    tiled_cpu = OrderOracle(geometry, tiled_points)
    tiled_gpu = OrderOracle(geometry, tiled_points, "gpu")
    refs, probes = np.arange(10, 8203), np.arange(8203, 12320)
    np.testing.assert_array_equal(
        tiled_gpu.counts(refs, probes, a, b),
        order_counts(tiled_cpu.query, refs, probes, a, b, tile=1024),
    )
    u = np.linspace(-0.5, 0.5, 1000)
    assert (
        np.max(abs(cp.asnumpy(geometry.primitive.gpu(u)) - geometry.primitive(u)))
        < 1e-12
    )
    generated = geometry.sprinkle(512, np.random.default_rng(53), "gpu")
    rng = np.random.default_rng(53)
    draws = rng.random((512, 4))
    draws = draws[rng.permutation(512)]
    u, v, y = generated[:, 0], generated[:, 1], generated[:, 2:]
    li = np.linalg.inv(geometry.matrix(-0.5, u))
    ri = np.linalg.inv(geometry.matrix(u, 0.5))
    bottom = 0.5 * np.einsum("ni,nij,nj->n", y, li, y)
    top = 1 - 0.5 * np.einsum("ni,nij,nj->n", y, ri, y)
    s = 0.5 * np.einsum("ni,nij,nj->n", y, li + ri, y)
    np.testing.assert_allclose(
        geometry.cdf(u) / geometry.cdf.prefix[-1], draws[:, 0], atol=1e-12, rtol=0
    )
    np.testing.assert_allclose(s, 1 - np.sqrt(draws[:, 1]), atol=1e-12, rtol=0)
    np.testing.assert_allclose(
        (v - bottom) / (top - bottom), draws[:, 3], atol=1e-11, rtol=0
    )


@pytest.mark.parametrize("q", [-0.1, np.pi**2, np.nan])
def test_invalid_geometry(q):
    with pytest.raises(ValueError):
        WaveGeometry(q)
    with pytest.raises(ValueError):
        BackgroundModel(q)


@pytest.mark.parametrize("q", [0, 0.25, 1, 4])
def test_global_probe_initialization(q):
    early, late = anchors()
    model = BackgroundModel(q)
    points = WaveGeometry(q).sprinkle(65536, np.random.default_rng(909))
    mu = model.moments(points, early, late)
    active = np.all(mu > 1e-5, axis=1)
    assert active.sum() >= 50
    points, mu = points[active], mu[active]
    recovered, residual, _ = triangulate(
        mu, Calibration(q, early, late, 0, 0, 0), initial=None
    )
    assert np.max(np.abs(recovered - points)) < 1e-11
    assert np.max(np.abs(residual)) < 1e-12


def test_spectrum_parity_invariance():
    early, late = anchors()
    rng = np.random.default_rng(513)
    points = rng.uniform(
        [-0.08, 0.42, -0.04, -0.04], [0.08, 0.58, 0.04, 0.04], (128, 4)
    )
    model = BackgroundModel(4)
    _, jac = model.moments(points, early, late, True)
    residual = rng.normal(0, 1e-4, jac.shape[:2])
    frequencies = np.arange(24, 257, 4)
    original = spectrum(
        points, residual, jac, Calibration(4, early, late, 0, 0, 0), frequencies
    )
    parity = np.array([1, 1, 1, -1])
    reflected = spectrum(
        points * parity,
        residual,
        jac * parity,
        Calibration(4, early * parity, late * parity, 0, 0, 0),
        frequencies,
    )
    for a, b in (
        ("amplitude_pos", "amplitude_neg"),
        ("amplitude_neg", "amplitude_pos"),
        ("amplitude", "amplitude"),
        ("whitened_amplitude", "whitened_amplitude"),
    ):
        np.testing.assert_allclose(original[a], reflected[b], atol=1e-12, rtol=0)
    assert original["peak_signed_frequency"] == -reflected["peak_signed_frequency"]
    assert (
        original["whitened_peak_signed_frequency"]
        == -reflected["whitened_peak_signed_frequency"]
    )


def test_reflected_gram_calibration(monkeypatch):
    import subspacing_observer as observer

    original = observer.flat_gram_initialization
    reflection = np.diag([1, 1, -1])
    assert np.linalg.det(reflection) == -1

    def reflected(pf, cross):
        t, spatial = original(pf, cross)
        return t, spatial @ reflection

    monkeypatch.setattr(observer, "flat_gram_initialization", reflected)
    early, late = anchors()
    points = np.vstack((early, late))
    model = BackgroundModel(4)
    pf = np.column_stack((model.interval(PAST, points), model.interval(points, FUTURE)))
    cross = model.interval(early[:, None], late[None])
    fit = calibrate(pf, cross, q=None, max_nfev=250)
    assert fit.rms < 1e-10
    assert abs(fit.q - 4) < 2e-5
    recovered = np.vstack((fit.early, fit.late))
    # Compare the inferred geometry modulo its unobservable transverse O(2) gauge.
    np.testing.assert_allclose(recovered[:, :2], points[:, :2], atol=2e-5, rtol=0)
    np.testing.assert_allclose(
        recovered[:, 2:] @ recovered[:, 2:].T,
        points[:, 2:] @ points[:, 2:].T,
        atol=2e-5,
        rtol=0,
    )


def test_spectrum_zero_symbol(monkeypatch):
    early, late = anchors()
    points = np.tile([0.01, 0.5, 0.02, 0.01], (8, 1))
    _, jac = BackgroundModel(1).moments(points, early, late, True)
    rng = np.random.default_rng(13)
    shear = rng.normal(size=jac.shape[:2]) + 1j * rng.normal(size=jac.shape[:2])
    shear[0] = 0
    monkeypatch.setattr(BackgroundModel, "shear_response", lambda *args: shear)
    residual = rng.normal(size=jac.shape[:2])
    residual[0] = 1e20  # Zero sensitivity must contribute exactly zero, even here.
    calibration = Calibration(1, early, late, 0, 0, 0)
    frequencies = np.arange(24, 257, 4)
    result = spectrum(points, residual, jac, calibration, frequencies)
    residual[0] = 0
    expected = spectrum(points, residual, jac, calibration, frequencies)
    np.testing.assert_array_equal(result["amplitude"], expected["amplitude"])
    assert np.all(np.isfinite(result["amplitude"]))
    assert result["peak_amplitude"] < 10
    shear[:] = 0
    result = spectrum(points, residual, jac, calibration, frequencies)
    assert np.all(result["amplitude"] == 0)
    assert result["s_perp_norm_sq_sum"] == 0


def test_two_tier_anchor_selection():
    geometry = WaveGeometry(4)
    points = geometry.sprinkle(8192, np.random.default_rng(53))
    oracle = OrderOracle(geometry, points)
    pilot = np.arange(len(points))
    core_a, core_b = select_anchors(oracle.query, pilot)
    early, late = select_anchors(oracle.query, pilot, calibration_count=10)
    np.testing.assert_array_equal(early[:4], core_a)
    np.testing.assert_array_equal(late[:4], core_b)
    assert len(early) == len(late) == 10
    assert oracle.query(early, late)[0].all()


@pytest.mark.parametrize("q", [0, 1e-320, 1e-12, 0.25, 1, 4, 9.8])
def test_fast_alpha_matches_hypergeometric(q):
    from scipy.special import hyp0f1

    model = BackgroundModel(q)
    length = np.r_[0, np.geomspace(1e-10, 1, 1000)]
    z = -q * length**2 / 4
    a, b = hyp0f1(2.5, z), hyp0f1(1.5, z)
    expected = length**2 * a / (6 * b)
    derivative = (
        2 * length * a / b
        - length**3
        * q
        / 2
        * (hyp0f1(3.5, z) / (2.5 * b) - a * hyp0f1(2.5, z) / (1.5 * b**2))
    ) / 6
    np.testing.assert_allclose(model.alpha(length), expected, atol=1e-14, rtol=2e-12)
    np.testing.assert_allclose(
        model.alpha_prime(length), derivative, atol=1e-14, rtol=2e-12
    )


def test_calibration_reports_unweighted_rms():
    early, late = anchors()
    points = np.vstack((early, late))
    model = BackgroundModel(4)
    rng = np.random.default_rng(741)
    pf = np.column_stack((model.interval(PAST, points), model.interval(points, FUTURE)))
    cross = model.interval(early[:, None], late[None])
    pf += rng.normal(0, 1e-5, pf.shape)
    cross += rng.normal(0, 1e-5, cross.shape)
    fit = calibrate(pf, cross, q=4, starts=1)
    recovered = np.vstack((fit.early, fit.late))
    pred = np.column_stack(
        (model.interval(PAST, recovered), model.interval(recovered, FUTURE))
    )
    raw = np.r_[
        (pred - pf).ravel(),
        (model.interval(fit.early[:, None], fit.late[None]) - cross).ravel(),
    ]
    assert fit.rms > 1e-7
    assert fit.rms == pytest.approx(np.sqrt(np.mean(raw**2)), abs=1e-15)


def test_calibration_seeds_each_q_bucket(monkeypatch):
    import subspacing_observer as observer

    solve = observer.least_squares
    guesses = []

    def record(fun, initial, **kwargs):
        if len(initial) > 6:
            guesses.append(initial[-1])
        return solve(fun, initial, **kwargs)

    monkeypatch.setattr(observer, "least_squares", record)
    early, late = anchors()
    points = np.vstack((early, late))
    model = BackgroundModel(1)
    pf = np.column_stack((model.interval(PAST, points), model.interval(points, FUTURE)))
    calibrate(
        pf,
        model.interval(early[:, None], late[None]),
        q=None,
        orientations=4,
        starts=1,
        max_nfev=1,
    )
    np.testing.assert_array_equal(guesses, [0.05, 0.5, 1.5, 4.0, 7.0])


def test_campaign_collects_both_modes_and_preserves_history(monkeypatch):
    import json
    from concurrent.futures import ThreadPoolExecutor
    from tempfile import TemporaryDirectory

    import run_subspacing_pilot as runner

    monkeypatch.setattr(runner, "ProcessPoolExecutor", ThreadPoolExecutor)

    with TemporaryDirectory(prefix="subspacing-test-", dir=ROOT) as directory:
        assert Path(directory).resolve().is_relative_to(ROOT.resolve())
        output = Path(directory) / "campaign.json"
        monkeypatch.setattr(runner, "primitive_benchmark", lambda backend: {})
        monkeypatch.setattr(runner, "stage_one", lambda: [])
        monkeypatch.setattr(runner, "campaign_analysis", lambda summary: {})

        def dataset(n, q, mode, r, seed, backend, max_probes):
            return [
                dict(
                    N=n,
                    q_true=q,
                    mode=mode,
                    r=r,
                    seed=seed,
                    known_q=known,
                    status="completed",
                )
                for known in (True, False)
            ]

        monkeypatch.setattr(runner, "finite_dataset", dataset)
        monkeypatch.setattr(sys, "argv", ["pilot", "--output", str(output)])
        runner.main()
        completed = json.loads(output.read_text())
        assert len(completed["stage2"]) == 36
        assert len(completed["stage3"]) == 70
        assert len({r["seed"] for r in completed["stage2"] + completed["stage3"]}) == 53
        assert sum(r["N"] == 2**23 for r in completed["stage3"]) == 10
        monkeypatch.setattr(
            sys, "argv", ["pilot", "--output", str(output), "--budget-seconds", "0"]
        )
        runner.main()
        skipped = json.loads(output.read_text())
        assert skipped["previous_campaigns"] == [completed]
        assert len(skipped["stage2"]) == 18 and len(skipped["stage3"]) == 35
        assert all(
            r["status"] == "not_run_budget"
            for r in skipped["stage2"] + skipped["stage3"]
        )


@pytest.mark.parametrize("q", [0.0, 0.05, 0.25, 1.0, 4.0, 7.5])
def test_interval_dq_matches_finite_differences(q):
    rng = np.random.default_rng(701)
    u1 = rng.uniform(-0.42, -0.05, 12)
    v1 = u1 + rng.uniform(0.05, 0.25, 12)
    first = np.column_stack((u1, v1, rng.normal(0, 0.08, (12, 2))))
    u2 = rng.uniform(0.05, 0.42, 12)
    v2 = rng.uniform(0.65, 0.96, 12)
    second = np.column_stack((u2, v2, rng.normal(0, 0.08, (12, 2))))
    analytic = _interval_dq(BackgroundModel(q), first, second)
    h = 1e-5 if q == 0.0 else 1e-6
    if q == 0.0:
        fd = (
            -3.0 * BackgroundModel(0.0).interval(first, second)
            + 4.0 * BackgroundModel(h).interval(first, second)
            - BackgroundModel(2.0 * h).interval(first, second)
        ) / (2.0 * h)
    else:
        fd = (
            BackgroundModel(q + h).interval(first, second)
            - BackgroundModel(q - h).interval(first, second)
        ) / (2.0 * h)
    np.testing.assert_allclose(analytic, fd, atol=1e-9, rtol=1e-9)


def test_calibrate_progressive_recovers_core_outer_trap():
    early = np.array(
        [
            [
                -0.2814036682282163,
                0.1150514357009205,
                0.03183286962884017,
                0.04694602907491351,
            ],
            [
                -0.20880779233937058,
                0.1463540660558268,
                0.07200862774744361,
                0.08689443975150364,
            ],
            [
                -0.24348055078681452,
                0.10476979326651027,
                0.03624893351146877,
                0.1204386786383423,
            ],
            [
                -0.31391832959620136,
                0.173328005745471,
                0.04068051927614124,
                -0.20804917653116461,
            ],
            [
                -0.43470592174545275,
                0.590042117582285,
                0.07367198172057185,
                -0.20017773072439976,
            ],
            [
                -0.21749787862204167,
                0.227765563768188,
                -0.2938651717323229,
                -0.13083534141105332,
            ],
            [
                -0.33953524749705066,
                0.34445397836746294,
                0.30787872324080146,
                0.13513900805566917,
            ],
            [
                -0.3092477047724013,
                0.312491185055621,
                -0.13053111854069713,
                0.20084247325346202,
            ],
            [
                -0.35949684338704924,
                0.4265110546980238,
                0.04968711364577901,
                -0.20654807140134868,
            ],
            [
                -0.10971334084699236,
                0.3110085068202186,
                -0.10532636544891008,
                0.05890112453428114,
            ],
        ]
    )
    late = np.array(
        [
            [
                0.3070655171603819,
                0.8288849625057595,
                -0.04860443949216915,
                0.03252197192624918,
            ],
            [
                0.26155706438365645,
                0.8029519166231333,
                0.04235056298083538,
                -0.01216845688109135,
            ],
            [
                0.2505487783706285,
                0.883441053530188,
                -0.00520460141751119,
                -0.11504124808732855,
            ],
            [
                0.2414222836469424,
                0.7669710292740713,
                0.07881353482742637,
                -0.06304542472650634,
            ],
            [
                -0.03547457112285696,
                0.9218172197202953,
                -0.16684725286047938,
                0.1312060341900859,
            ],
            [
                0.3258421852310549,
                0.6486670358483027,
                0.2962231767484797,
                -0.2604615333242417,
            ],
            [
                0.10349873585239633,
                0.8713628808136454,
                -0.1478639566619421,
                -0.16589321142956984,
            ],
            [
                0.16374360169615598,
                0.8239013988558893,
                -0.07723935726195275,
                0.25724752884754826,
            ],
            [
                0.2480480279228474,
                0.8186727672961132,
                -0.2960421789775721,
                0.04368262383329786,
            ],
            [
                0.1181538706954256,
                0.7021025876964837,
                -0.02829683698165466,
                -0.2916139351149544,
            ],
        ]
    )
    model = BackgroundModel(4.0)
    all_anchors = np.vstack((early, late))
    pf = np.column_stack(
        (model.interval(PAST, all_anchors), model.interval(all_anchors, FUTURE))
    )
    cross = model.interval(early[:, None], late[None])
    direct = calibrate(pf, cross, q=None, starts=1)
    assert direct.rms > 2e-4
    progressive = calibrate_progressive(pf, cross, q=None, starts=1)
    assert progressive.rms < 1e-12
    assert progressive.q == pytest.approx(4.0, abs=1e-9)


def test_fused_gpu_counts_matches_cpu_and_gemm():
    cp = pytest.importorskip("cupy")
    if cp.cuda.runtime.getDeviceCount() == 0:
        pytest.skip("no CUDA device")
    geometry = WaveGeometry(4.0, "circular_wave", 1 / 64)
    points = geometry.sprinkle(900, np.random.default_rng(702), "gpu")
    cpu = OrderOracle(geometry, points, "cpu")
    gpu = OrderOracle(geometry, points, "gpu")
    refs = np.arange(28, 388)
    probes = np.arange(388, 900)  # 512 probes -> triggers fused CUDA kernel
    early14, late14 = np.arange(14), np.arange(14, 28)
    for early, late in (((), ()), (early14, late14)):
        fused = gpu.counts(refs, probes, early, late)
        gemm = np.vstack(
            [
                gpu.counts(refs, probes[a:b], early, late)
                for a, b in ((0, 255), (255, 510), (510, 512))
            ]
        )
        reference = order_counts(cpu.query, refs, probes, early, late)
        np.testing.assert_allclose(fused, reference, atol=1e-14, rtol=0)
        np.testing.assert_allclose(fused, gemm, atol=1e-14, rtol=0)


def test_huber_whittle_spectrum_avoids_zero_c_ref_and_is_scale_invariant():
    rng = np.random.default_rng(42)
    n_pts = 1500
    u = rng.uniform(-0.35, 0.35, n_pts)
    v = u + rng.uniform(0.3, 0.6, n_pts)
    pts = np.column_stack((u, v, rng.normal(0, 0.08, (n_pts, 2))))
    early = np.array(
        [
            [-0.30, 0.10, 0.05, 0.02],
            [-0.28, 0.12, -0.04, 0.05],
            [-0.32, 0.08, 0.02, -0.05],
            [-0.25, 0.14, -0.05, -0.02],
            [-0.27, 0.11, 0.06, 0.01],
        ]
    )
    late = np.array(
        [
            [0.30, 0.90, 0.04, -0.02],
            [0.28, 0.88, -0.05, 0.04],
            [0.32, 0.92, 0.01, 0.05],
            [0.26, 0.86, -0.03, -0.05],
            [0.27, 0.89, 0.05, -0.01],
        ]
    )
    model = BackgroundModel(1.0)
    cal = Calibration(1.0, early, late, 0.0, 1.0, 0)
    shear = model.shear_response(pts, early, late)
    jac = np.empty((n_pts, shear.shape[1], 4))
    jac[:, 0, :] = model.interval(PAST, pts, True)[2]
    jac[:, 1, :] = model.interval(pts, FUTURE, True)[1]
    for idx, anchor in enumerate(early):
        jac[:, idx + 2, :] = model.interval(anchor, pts, True)[2]
    for idx, anchor in enumerate(late):
        jac[:, idx + 2 + len(early), :] = model.interval(pts, anchor, True)[1]
    perp = tangent_project(shear, jac)
    freqs = np.linspace(10.0, 120.0, 111)
    srng = np.random.default_rng(0)
    amp = 0.04 * np.cos(8.0 * u) + srng.normal(0, 0.04, n_pts)
    res = perp * amp[:, None]
    spec = spectrum(pts, res, jac, cal, freqs)
    pwr = 0.5 * (spec["amplitude_pos"] ** 2 + spec["amplitude_neg"] ** 2)
    naive_med = float(np.median(freqs**2 * np.maximum(pwr - spec["shot_sd"] ** 2, 0.0)))
    assert naive_med == 0.0
    assert spec["c_ref_estimate"] > 0.0
    assert np.isfinite(spec["whitened_peak_z"]) and np.isfinite(spec["whitened_snr"])
    scaled = spectrum(pts, 2.5 * res, jac, cal, freqs)
    np.testing.assert_allclose(
        scaled["whitened_amplitude"], spec["whitened_amplitude"], atol=1e-10, rtol=1e-10
    )
    assert scaled["whitened_peak_z"] == pytest.approx(
        spec["whitened_peak_z"], abs=1e-10
    )
    assert scaled["whitened_snr"] == pytest.approx(spec["whitened_snr"], abs=1e-10)


def test_calibrate_progressive_n_ref_triggers_multistart_escalation():
    pf = np.array(
        [
            [0.0005207062, 0.4157238007],
            [0.0012936592, 0.2977190018],
            [0.0006451607, 0.3661980629],
            [0.0007896423, 0.334145546],
            [0.4924387932, 0.0001168251],
            [0.3676896095, 0.0009322166],
            [0.2675991058, 0.001970768],
            [0.3140354156, 0.001203537],
        ]
    )
    cross = np.array(
        [
            [0.1905422211, 0.1313233376, 0.0894527435, 0.107688427],
            [0.1318621635, 0.0857362747, 0.0540194511, 0.0689635277],
            [0.1637330055, 0.1121683121, 0.0714731216, 0.0866923332],
            [0.1486663818, 0.1001653671, 0.0677642822, 0.0880713463],
        ]
    )
    direct = calibrate(pf, cross, q=None, starts=1)
    assert 1e-4 < direct.rms < 2e-4
    # Below both thresholds when n_ref is omitted: stays at single-start fit.
    unescalated = calibrate_progressive(pf, cross, q=None, starts=1)
    assert unescalated.rms == pytest.approx(direct.rms, abs=1e-12)
    # Large n_ref raises rms * sqrt(n_ref) >= 0.35 even with 4x4 anchors -> multi-start.
    escalated = calibrate_progressive(pf, cross, q=None, n_ref=4_500_000, starts=1)
    assert escalated.rms < 1e-12


def test_huber_whittle_w4_tail_and_scale_invariance():
    rng = np.random.default_rng(77)
    n_pts = 1800
    u = rng.uniform(-0.35, 0.35, n_pts)
    v = u + rng.uniform(0.3, 0.6, n_pts)
    pts = np.column_stack((u, v, rng.normal(0, 0.08, (n_pts, 2))))
    early = np.array(
        [
            [-0.30, 0.10, 0.05, 0.02],
            [-0.28, 0.12, -0.04, 0.05],
            [-0.32, 0.08, 0.02, -0.05],
            [-0.25, 0.14, -0.05, -0.02],
            [-0.27, 0.11, 0.06, 0.01],
        ]
    )
    late = np.array(
        [
            [0.30, 0.90, 0.04, -0.02],
            [0.28, 0.88, -0.05, 0.04],
            [0.32, 0.92, 0.01, 0.05],
            [0.26, 0.86, -0.03, -0.05],
            [0.27, 0.89, 0.05, -0.01],
        ]
    )
    model = BackgroundModel(4.0)
    cal = Calibration(4.0, early, late, 0.0, 1.0, 0)
    shear = model.shear_response(pts, early, late)
    jac = np.empty((n_pts, shear.shape[1], 4))
    jac[:, 0, :] = model.interval(PAST, pts, True)[2]
    jac[:, 1, :] = model.interval(pts, FUTURE, True)[1]
    for idx, anchor in enumerate(early):
        jac[:, idx + 2, :] = model.interval(anchor, pts, True)[2]
    for idx, anchor in enumerate(late):
        jac[:, idx + 2 + len(early), :] = model.interval(pts, anchor, True)[1]
    perp = tangent_project(shear, jac)
    # Smooth quadratic + low-mode u warp plus white shot noise induces steep low-w tail.
    drift = 0.06 * np.cos(24.0 * u) + 0.05 * np.sin(28.0 * u)
    amp = drift + rng.normal(0, 0.03, n_pts)
    res = perp * amp[:, None]
    freqs = np.arange(24.0, 257.0, 4.0)
    spec = spectrum(pts, res, jac, cal, freqs)
    assert spec["c2_steep_estimate"] > 0.0
    assert spec["c_ref_estimate"] > 0.0
    assert spec["whitened_peak_z"] < 3.5
    scaled = spectrum(pts, 3.7 * res, jac, cal, freqs)
    np.testing.assert_allclose(
        scaled["whitened_amplitude"], spec["whitened_amplitude"], atol=1e-9, rtol=1e-9
    )
    assert scaled["c2_steep_estimate"] == pytest.approx(
        3.7 * spec["c2_steep_estimate"], rel=1e-9
    )


def test_neutral_whittle_preserves_narrowband_signal_without_z3_ceiling():
    rng = np.random.default_rng(109)
    n_pts = 1800
    u = rng.uniform(-0.35, 0.35, n_pts)
    v = u + rng.uniform(0.3, 0.6, n_pts)
    pts = np.column_stack((u, v, rng.normal(0, 0.08, (n_pts, 2))))
    early = np.array(
        [
            [-0.30, 0.10, 0.05, 0.02],
            [-0.28, 0.12, -0.04, 0.05],
            [-0.32, 0.08, 0.02, -0.05],
            [-0.25, 0.14, -0.05, -0.02],
            [-0.27, 0.11, 0.06, 0.01],
        ]
    )
    late = np.array(
        [
            [0.30, 0.90, 0.04, -0.02],
            [0.28, 0.88, -0.05, 0.04],
            [0.32, 0.92, 0.01, 0.05],
            [0.26, 0.86, -0.03, -0.05],
            [0.27, 0.89, 0.05, -0.01],
        ]
    )
    model = BackgroundModel(4.0)
    cal = Calibration(4.0, early, late, 0.0, 1.0, 0)
    shear = model.shear_response(pts, early, late)
    jac = np.empty((n_pts, shear.shape[1], 4))
    jac[:, 0, :] = model.interval(PAST, pts, True)[2]
    jac[:, 1, :] = model.interval(pts, FUTURE, True)[1]
    for idx, anchor in enumerate(early):
        jac[:, idx + 2, :] = model.interval(anchor, pts, True)[2]
    for idx, anchor in enumerate(late):
        jac[:, idx + 2 + len(early), :] = model.interval(pts, anchor, True)[1]
    perp = tangent_project(shear, jac)
    noise = rng.normal(0, 0.015, n_pts) + 1j * rng.normal(0, 0.015, n_pts)
    # Inject a complex chiral narrowband wave at r=64 across increasing amplitudes.
    sig1 = 0.008 * np.exp(1j * 64.0 * u)
    sig2 = 0.025 * np.exp(1j * 64.0 * u)
    freqs = np.arange(24.0, 257.0, 4.0)
    sp1 = spectrum(pts, perp * (sig1 + noise)[:, None], jac, cal, freqs)
    sp2 = spectrum(pts, perp * (sig2 + noise)[:, None], jac, cal, freqs)
    assert sp1["whittle_converged"] and sp2["whittle_converged"]
    assert abs(sp1["whitened_peak_frequency"] - 64.0) <= 4.0
    assert abs(sp2["whitened_peak_frequency"] - 64.0) <= 4.0
    # Previously, S2's 2*sqrt(rho-4.5) cusp absorbed strong narrowband peaks near Z~3.0.
    assert sp1["whitened_peak_z"] > 6.0
    assert sp2["whitened_peak_z"] > sp1["whitened_peak_z"] + 5.0


def test_warped_background_volume_nec_and_order():
    grid = np.linspace(-0.5, 0.5, 501)
    h = 1e-4
    for q_val in (1.0, 4.0):
        wg_q = WaveGeometry(q_val, "warped_background", 1.0 / 64.0)
        a_vals = wg_q._focus_a(grid)
        assert np.all(a_vals > 0.4)
        # Concave focusing (R_uu = -2 a''/a > 2.0) everywhere on [-0.5, 0.5].
        a_plus = wg_q._focus_a(grid[1:-1] + h)
        a_minus = wg_q._focus_a(grid[1:-1] - h)
        dda = (a_plus - 2.0 * a_vals[1:-1] + a_minus) / (h * h)
        assert np.all(-2.0 * dda / a_vals[1:-1] > 2.0)

    wg = WaveGeometry(4.0, "warped_background", 1.0 / 64.0)
    pts = wg.sprinkle(4000, np.random.default_rng(785_000), "cpu")
    oracle_cpu = OrderOracle(wg, pts[:200], "cpu")
    fw_c, _ = oracle_cpu.query(np.arange(100), np.arange(100, 200))
    # Verify exact numerical quadrature match on sample pairs.
    from scipy.integrate import quad

    for i in range(25):
        u1, v1, y1 = pts[i, 0], pts[i, 1], pts[i, 2:]
        u2, v2, y2 = pts[100 + i, 0], pts[100 + i, 1], pts[100 + i, 2:]
        if u2 > u1:
            m_q = quad(lambda w: 1.0 / float(wg._focus_a(w) ** 2), u1, u2)[0]
            expected = bool((v2 - v1) >= 0.5 * float(np.sum((y2 - y1) ** 2)) / m_q)
        else:
            expected = False
        assert bool(fw_c[i, i]) == expected

    cp = pytest.importorskip("cupy")
    pts_g = wg.sprinkle(500, np.random.default_rng(785_001), "gpu")
    fw_gpu, bw_gpu = OrderOracle(wg, pts_g, "gpu").query(
        np.arange(100), np.arange(100, 500)
    )
    fw_ref, bw_ref = OrderOracle(wg, pts_g, "cpu").query(
        np.arange(100), np.arange(100, 500)
    )
    cp.get_default_memory_pool().free_all_blocks()
    assert np.array_equal(fw_gpu, fw_ref) and np.array_equal(bw_gpu, bw_ref)


def test_circular_wave_physical_volume_carries_cosh2beta_factor():
    from scipy.integrate import quad

    # At q=1, lam=0.5 (r=2): cosh(2*beta) = sqrt(1 + 4*q*lam^2) = sqrt(2).
    wg = WaveGeometry(1.0, "circular_wave", 0.5)
    assert np.isclose(wg.volume_factor, np.sqrt(2.0), rtol=1e-12)
    assert np.isclose(
        wg.volume, wg.volume_factor * np.pi * float(wg.cdf.prefix[-1]), rtol=1e-12
    )
    full = wg.interval_volume(PAST, FUTURE)
    assert np.isclose(full, wg.volume, rtol=1e-6)
    mid = np.array([0.0, 0.5, 0.02, -0.01])
    sub = wg.interval_volume(PAST, mid)
    sub_expected = quad(
        lambda u: wg.volume_factor * float(wg.slice_density(u)), -0.5, 0.0
    )[0]
    dy = mid[2:] - PAST[2:]
    margin = float(
        mid[1] - PAST[1] - 0.5 * dy @ np.linalg.inv(wg.matrix(-0.5, 0.0)) @ dy
    )
    # Check interval_volume against independent integration of sqrt(|det g|).
    sub_exact = quad(
        lambda u: float(
            np.pi
            * margin**2
            * wg.volume_factor
            * (np.cos(u) ** 2)
            * np.sqrt(
                np.linalg.det(wg.matrix(-0.5, u))
                * np.linalg.det(wg.matrix(u, 0.0))
                / np.linalg.det(wg.matrix(-0.5, 0.0))
            )
        ),
        -0.5,
        0.0,
    )[0]
    assert sub_expected > 0.0
    assert np.isclose(sub, sub_exact, rtol=1e-6)
    pop = wg.population(mid[None], np.empty((0, 4)), np.empty((0, 4)))
    assert np.isclose(pop[0, 0], sub_exact / wg.volume, rtol=1e-6)


def test_whittle_converged_rejects_failed_fallback_start(monkeypatch):
    import subspacing_observer as sub_obs
    from scipy.optimize import OptimizeResult

    rng = np.random.default_rng(211)
    n_pts = 1200
    u = rng.uniform(-0.35, 0.35, n_pts)
    v = u + rng.uniform(0.3, 0.6, n_pts)
    pts = np.column_stack((u, v, rng.normal(0, 0.08, (n_pts, 2))))
    early = np.array([[-0.30, 0.10, 0.05, 0.02], [-0.28, 0.12, -0.04, 0.05]])
    late = np.array([[0.30, 0.90, 0.04, -0.02], [0.28, 0.88, -0.05, 0.04]])
    model = BackgroundModel(4.0)
    cal = Calibration(4.0, early, late, 0.0, 1.0, 0)
    shear = model.shear_response(pts, early, late)
    jac = np.empty((n_pts, shear.shape[1], 4))
    jac[:, 0, :] = model.interval(PAST, pts, True)[2]
    jac[:, 1, :] = model.interval(pts, FUTURE, True)[1]
    for idx, anchor in enumerate(early):
        jac[:, idx + 2, :] = model.interval(anchor, pts, True)[2]
    for idx, anchor in enumerate(late):
        jac[:, idx + 2 + len(early), :] = model.interval(pts, anchor, True)[1]
    perp = tangent_project(shear, jac)
    # Inject both w^-1 and w^-2 red background so the global minimum is interior 2D.
    noise = rng.normal(0, 0.012, n_pts) + 1j * rng.normal(0, 0.012, n_pts)
    f_band = np.arange(24.0, 165.0, 8.0)
    low_modes = sum(
        (0.003 * (60.0 / fk) + 0.008 * (30.0 / fk) ** 2)
        * np.exp(1j * fk * u + 1j * rng.uniform(0, 2 * np.pi))
        for fk in f_band
    )
    residual = perp * (noise + low_modes)[:, None]
    freqs = np.arange(24.0, 193.0, 4.0)

    real_sp = spectrum(pts, residual, jac, cal, freqs)
    assert real_sp["whittle_converged"] is True
    assert real_sp["c1_estimate"] > 0.0 and real_sp["c2_steep_estimate"] > 0.0
    var_shot = max(real_sp["shot_sd"] ** 2, 1e-30)
    ok_pt = np.array(
        [
            np.log(real_sp["c1_estimate"] ** 2 / var_shot),
            np.log(real_sp["c2_steep_estimate"] ** 2 / var_shot),
        ]
    )
    subopt_pt = ok_pt + np.array([0.05, 0.05])
    calls = {"n": 0}

    def mixed_minimize(fun, x0, **kwargs):
        calls["n"] += 1
        if calls["n"] == 1:
            val, grad = fun(subopt_pt)
            return OptimizeResult(
                x=subopt_pt,
                fun=float(val),
                jac=grad,
                success=True,
                status=0,
                message="converged suboptimal start",
            )
        # Subsequent starts fail at a strictly lower objective (ok_pt): must be ignored.
        val, grad = fun(ok_pt)
        return OptimizeResult(
            x=ok_pt,
            fun=float(val),
            jac=grad,
            success=False,
            status=2,
            message="abnormal termination at lower objective",
        )

    monkeypatch.setattr(sub_obs, "minimize", mixed_minimize)
    sp_mixed = spectrum(pts, residual, jac, cal, freqs)
    assert sp_mixed["whittle_converged"] is True
    assert sp_mixed["whittle_n_2d_ok"] == 1
    assert np.isclose(
        sp_mixed["c1_estimate"],
        real_sp["c1_estimate"] * np.exp(0.025),
        rtol=1e-6,
    )

    def all_fail_minimize(fun, x0, **kwargs):
        val, grad = fun(ok_pt)
        return OptimizeResult(
            x=ok_pt,
            fun=float(val),
            jac=grad,
            success=False,
            status=2,
            message="all 2D starts failed",
        )

    monkeypatch.setattr(sub_obs, "minimize", all_fail_minimize)
    sp_fail = spectrum(pts, residual, jac, cal, freqs)
    assert sp_fail["whittle_n_2d_ok"] == 0
    assert sp_fail["whittle_converged"] is False
    assert sp_fail["whittle_selected_grad_inf"] < 1e-5


def test_sheared_background_weyl_nec_quad_and_gpu_parity():
    from scipy.integrate import quad

    wg = WaveGeometry(4.0, "sheared_background", 1.0 / 64.0)
    grid = np.linspace(-0.5, 0.5, 501)
    s1, s2, theta0 = wg.shear
    beta_p = s1 + 2.0 * s2 * grid
    beta_pp = np.full_like(grid, 2.0 * s2)
    r_uu = 2.0 * (wg.q - beta_p**2)
    weyl_tidal = 2.0 * (beta_pp - 2.0 * wg.k * np.tan(wg.k * grid) * beta_p)
    assert np.all(r_uu > 7.9)
    assert np.max(np.abs(weyl_tidal)) > 0.5
    assert np.isclose(wg.volume, wg.interval_volume(PAST, FUTURE), rtol=1e-6)

    # Compare WaveGeometry.matrix against independent quad of gamma^{-1}(u).
    rot = np.array(
        [[np.cos(theta0), -np.sin(theta0)], [np.sin(theta0), np.cos(theta0)]]
    )
    for u1, u2 in ((-0.41, 0.19), (-0.12, 0.44)):
        got = wg.matrix(u1, u2)
        expected = np.zeros((2, 2))
        for i in range(2):
            for j in range(2):

                def entry(w, ii=i, jj=j):
                    bw = float(s1 * w + s2 * w * w)
                    ginv = (
                        rot
                        @ np.diag([np.exp(-2.0 * bw), np.exp(2.0 * bw)])
                        @ rot.T
                        / (np.cos(wg.k * w) ** 2)
                    )
                    return float(ginv[ii, jj])

                expected[i, j] = quad(entry, u1, u2, epsabs=1e-12, epsrel=1e-12)[0]
        assert np.allclose(got, expected, atol=1e-11, rtol=1e-11)

    pts = wg.sprinkle(3000, np.random.default_rng(787_100), "cpu")
    oracle_cpu = OrderOracle(wg, pts[:200], "cpu")
    fw_c, _ = oracle_cpu.query(np.arange(100), np.arange(100, 200))
    for i in range(20):
        u1, v1, y1 = pts[i, 0], pts[i, 1], pts[i, 2:]
        u2, v2, y2 = pts[100 + i, 0], pts[100 + i, 1], pts[100 + i, 2:]
        if u2 > u1:
            mat = wg.matrix(u1, u2)
            dy = y2 - y1
            expected = bool((v2 - v1) >= 0.5 * float(dy @ np.linalg.inv(mat) @ dy))
        else:
            expected = False
        assert bool(fw_c[i, i]) == expected

    cp = pytest.importorskip("cupy")
    pts_g = wg.sprinkle(500, np.random.default_rng(787_101), "gpu")
    fw_gpu, bw_gpu = OrderOracle(wg, pts_g, "gpu").query(
        np.arange(100), np.arange(100, 500)
    )
    fw_ref, bw_ref = OrderOracle(wg, pts_g, "cpu").query(
        np.arange(100), np.arange(100, 500)
    )
    cp.get_default_memory_pool().free_all_blocks()
    assert np.array_equal(fw_gpu, fw_ref) and np.array_equal(bw_gpu, bw_ref)
