# Sub-2 Causal-Cone Gravitational-Wave Spectroscopy 논문 투고 패키지 (`S4d` 확증본 — Round 4 최종 투고본)

## 패키지 생성 방법

```powershell
python docs/paper/subspacing_wave/make_figures.py
python docs/paper/subspacing_wave/build_submission.py outputs/submissions/subspacing-wave-s4d
```

## 최종 교정 및 Round 3 수렴 반영 내역 (`S4d`, `4961db6 -> 6673113 -> 46d5cb5`)

1. **동결 무결성 및 계보 보존**:
   - `S1`–`S3`, `S4`–`S4d`의 모든 동결 파일(`docs/prereg/`, `docs/paper/subspacing_wave/data/`, `experiments/`, `tests/`) `git diff 46d5cb5` 0바이트 보존.
   - 투고 직전 원격 브랜치 `origin/codex/subspacing-order-detector` fast-forward push 및 Public 공개 확인 필수(`R3-B14`).
2. **Round 3 차단 지적(`R3-B1`–`R3-B13`) 정밀 교정 및 방어적 서술 ~50% 압축 (본문 산문 8,440 → 4,312단어[51%], 18p → 12p)**:
   - 중복 서술·미보관 탐색 수치(`0/262,144`, `~43%`, `~25–30%`, `Delta q`)·과잉 구현 나열을 제거하고 핵심 물리 수식·Table 1–2·Fig. 1–4·투명 공시·19편 참고문헌을 100% 보존한 자족적 CQG 투고본으로 슬림화(`Data availability statement` 표준 절명, `T_diam` 기호 분리, `cover_letter.md` `"unbiased"` 제거).
   - **기하·수식**: `sheared_background` 비진공 대조군에서 전체 Riemann $R_{uAuB}$와 무대각합 Weyl $C_{uAuB}=R_{uAuB}-\tfrac12 R_{uu}\delta_{AB}$ 구분(`R3-B6`), Rosen 차트 양의 정부호성 기반 중심 측지선 증명 및 4개 모드(`circular`/`background`/`warped`/`sheared`) 역계량 적분핵 명시(`R3-B7`), 서론 주기당 ~500 사건(평면 대칭 반송파) 1문장 추가, Stage 4 focusing 보정 기호 `h_i` 분리(`f_i` 충돌 해소).
   - **코드·통계·부록**: `tip_min >= 2.00e-4 by construction` 과장 삭제(관측 최솟값 `2.007e-4` 및 최종 `1.0e-4` 수축·`pts_safe` 롤백 범위 정정, `R3-B1`), `W8p_q4` `obs_seed` 사용처(초기화+조건부 rim relocation, 무작위 치환 라벨) 및 파생 시드(`59.6M`) 공시(`R3-B8`), `G3b` 실패의 파일럿 대비 효과크기 반감(`+0.99 -> +0.510`) + House Rule 정합화(`R3-B10`), `P4` 성분별 검정력(`>=93.1%`, 최소 `93.16%`, `p=0.80`/`0.025–0.030` 포함, `R3-B4`), `S3` pair-triangulation 7개 암 한정(`R3-B5`), `audit_receipt`의 20개 `pass/fail` 플래그 대조 범위(`R3-B12`) 및 `freeze_manifest.json` 혼합 `12 LF + 1 CRLF` 안내(`R3-B13`).
   - **Table 2 가독성 복원 (`R3-B3`, `R3-B11`)**: `G0` 셀을 간결화(`170 blind + 18 valley*`)하고 상세 주석을 표 하단 각주로 분리해 표 본문 글자 크기를 정상 가독성(`~7.5 pt` 이상)으로 복원.
3. **그림 4종 및 투고 패키지 최종 정리**:
   - `Fig3a` 캡션 오프셋 범위 `[-36, +258]` 및 명목 고-$N$ `50/50`(실현 $N\ge 8192$ `42/42`) 교정(`R3-B2`), `Fig4b` 좌연속 경험적 초과확률 $\widehat{P}(Z \ge z)$ (`step(..., where="pre")` on unique values, `R3-B9`), `Fig1a` 텍스트-점선 겹침 방지 흰색 `bbox`, `Fig2a` 범례 `{+}` 공백 대칭화.
   - `build_submission.py`: `cover_letter.pdf` 여백 `19mm`/`10.5pt`로 깔끔한 1페이지 구성, `tectonic` 미설치 시 명확한 예외 안내, 무경고 빌드(`manuscript.pdf`, `manuscript_source.zip`, `abstract.txt`, `cover_letter.pdf`).
