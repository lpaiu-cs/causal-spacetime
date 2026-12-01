# Sub-2 Causal-Cone Gravitational-Wave Spectroscopy 논문 투고 패키지 (`S4d` 확증본 — Round 2 교정 완료)

## 패키지 생성 방법

```powershell
python docs/paper/subspacing_wave/make_figures.py
python docs/paper/subspacing_wave/build_submission.py outputs/submissions/subspacing-wave-s4d
```

## 전면 개편 및 Round 1·2 3자 교차 검토 반영 내역 (`S4d`, `4961db6 -> 6673113 -> 46d5cb5`)

1. **브랜치 동기화 및 동결 무결성 보존**:
   - `codex/subspacing-order-detector`를 `codex/sub2-cone-confirmatory`(`46d5cb5`)로 순수 fast-forward 동기화 완료.
   - `S1`–`S3`, `S4`–`S4d`의 모든 동결 소스 파일 및 해시 일절 미변경(`docs/prereg/`, `docs/paper/subspacing_wave/data/`, `experiments/`, `tests/` `git diff 46d5cb5` 0건).
2. **`note.tex` CQG 투고용 자족적 물리 논문 개편 및 Round 2 Blocking 14건 전면 반영**:
   - **수식·기하·코드 정합 완결**:
     - 식 `(11)`(`eq:wavekick`) wave-kick의 $-$ 부호 및 $\Delta\vec{Y}_{ij}$ 정규화, 식 `(20)`(`eq:ori_margin`)–`(21)`(`eq:rao_score`)의 방향성 마진 $\tilde{g}_{ij} = \operatorname{sgn}(\Delta a_{ij})(T_j - T_i) - |\vec{x}_j - \vec{x}_i|$ 및 $s_{ij}$ 정의를 명시해 과거 광원뿔 기호 충돌(`R2-B14`) 완전 해소.
     - 12점 Gauss–Legendre 구적 오차 상한을 분모 $I_q(0,1)$ 포함 실측 기준(`q=4`: `<2e-5`, `q=1`: `<1e-12`, `q<=5.5`: `<1e-3`)으로 정정(`R2-B2`).
     - 초록 `r > 9.54 N^{1/4}`, `tip_min >= 2.00e-4 (min 2.007e-4, by construction)`, 중앙 곡률 `C_mid` 및 정지계 부스트 불변량 $T^2|E_{\mathrm{mid}}| = (\Delta u)^2|R_{uAuB}(0)|$ (`124.3, 180.2, 260.1, 380.1, 190.0`) 정정(`R2-B4`), $(u,v,y)$ 차트 $\sqrt{|\det g_y|}$·중심 측지선 $\dd\tau=\sqrt{2}\,\dd u$ 정당성·null rotation 정렬 보강.
     - `V_valley_q4` 내부 코어 마스크(`T in [0.2, 0.8]`, `|x| <= 0.70 min(T, 1-T)`, `a in [0.06, 0.94]`, `du/da in [0.54, 1.56]`), 비중심 `r2_deg3`, $G_7$-정렬 중점 현, `N <= 8192` 범위, $\mathcal{L}_{\mathrm{hinge}}$·$\mathcal{L}_{pf}$·$Z(q)$ 수식 및 Stage 1 3-구간 분기(`W8p` 8/16건 `N_actual < 8192`)·Stage 2 $\lambda_{pf}\in(0.35, 0.03)$·`pts_safe` 롤백 규칙 반영(`R2-B5`, `R2-B10`).
     - `p7[6]=Y_2` 스캔의 고정 횡방향 틀 비불변성 및 대칭 비교 표현(`0/82`, pooled Wilson 상한 `0.045`, 그룹별 `0.107–0.149`) 정정(`R2-B8`).
   - **통계·사전등록·범위 투명 공시**:
     - `W8p_q4` 16건의 `obs_seed == phi_seed` (`57_335_000+i`, 초기화 선택 전용) 결합을 초록·Sec. 5.2·부록 A·커버레터에 투명 공시하고 기술적 관찰로 한정(`R2-B1`, fixed-$N$ 주 결과 무관).
     - `G6` 95% CI `[+0.287, +0.405]`가 `+0.299`($s_{\mathrm{th}}(1.85;\gamma_{\mathrm{val}})$)를 **포함**하고 `+0.419` 아래에서 끝남을 정정하고 `W8->W16` SE 산식(unpooled `0.075` / pooled OLS `0.076`) 명시(`R2-B3`).
     - `S3` legacy 부피 관례(`W1` `6.75` vs `6.74`), `S3` 주 $q=4$ ladder 범위(`[3.14, 3.67]`), `S4c` 노출 암(`G1/G1m/G2a/G3` 재실행), `audit_receipt`의 실제 검증 범위(7개 비자명 레짐, `798` 유의쌍, CPU 오라클, 6건 GPU replay 스칼라 필드), $\alpha=1.65$ 외삽의 동결 대역 $\Omega=[36, 320]$ 초과, `P4` 검정력 표(`>=93.2%`) 출처 및 CQG 양식(`Paper`, 제목 `"a non-convex Brinkmann soft valley"`, `Keywords:`, `Data and Code Availability`, `Author Disclosures`, 참고문헌 19건 `Rosen 1937` 추가 및 첫 인용 순 정렬) 반영.
3. **고품질 벡터 그림 4종 (`Fig1.pdf`–`Fig4.pdf`) 개선 및 시각 검수**:
   - `Z_TH=3.75`·`LOCK_TOL=4.0` 일치 단언 및 결정론적 PDF 메타데이터(`CreationDate=None`) 추가.
   - `Fig2a` `post-hoc [+0.299, +0.419]` 범례·귀무 마커 3종 캡션 명시, `Fig3a` `W2_q4` 포함(6개 파동 암 전체)·`±10.2` 클리핑 명시, `Fig3b` `xlim` 확대 및 `Warp` 주석 불투명 배경으로 겹침 완전 해소, `Fig4a` 금색 점 `zorder` 상향, `Fig4b` 정렬 관측값 기반 정확한 계단함수(`step`) 적용.
4. **투고 패키지 빌더 원자화 (`CQG` 단일 수신처)**:
   - `build_submission.py`에 임시 스테이징 디렉터리 기반 원자적 교체, 중첩 중괄호 지수 보존, `\approx` 치환 버그 수정, 미등록 매크로 잔존 시 `ValueError` 차단을 추가해 `manuscript.pdf`, `manuscript_source.zip`, `abstract.txt`, `cover_letter.pdf` 무경고 빌드 완료.
