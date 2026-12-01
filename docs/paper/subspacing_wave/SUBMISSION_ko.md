# Sub-2 Causal-Cone Gravitational-Wave Spectroscopy 논문 투고 패키지 (`S4d` 확증본)

## 패키지 생성 방법

```powershell
python docs/paper/subspacing_wave/make_figures.py
python docs/paper/subspacing_wave/build_submission.py outputs/submissions/subspacing-wave-s4d
```

## 전면 개편 및 3자 교차 검토 반영 내역 (`S4d`, `4961db6 -> 6673113 -> 46d5cb5`)

1. **브랜치 동기화 및 동결 무결성 보존**:
   - `codex/subspacing-order-detector`를 `codex/sub2-cone-confirmatory`(`46d5cb5`)로 순수 fast-forward 동기화 완료.
   - `S1`–`S3`, `S4`–`S4d`의 모든 동결 소스 파일 및 해시 일절 미변경(`docs/prereg/`, `docs/paper/subspacing_wave/data/`, `experiments/`, `tests/` `git diff 46d5cb5` 0건).
2. **`note.tex` CQG 투고용 자족적 물리 논문 개편 및 3자 교차 검토 전면 반영**:
   - **미출판 내부 `.md` 인용 전면 제거**: 저장소 `.md` 참고문헌을 전량 삭제하고 Rosen 인과 관계(Prop. 2.1), exact conformal Minkowski 차트 및 $\mathrm{Beta}(2,2)$ 부피 법칙, 휴리스틱 $\sigma = N^{-\gamma}$ 스케일링, Schwarzian–Brinkmann 3중 변위 비볼록 계곡, 부분 흡수 vs 경계층 매칭을 본문에 자족적으로 유도(참고문헌은 학술지 논문·단행본 장·CERN 보고서·arXiv 프리프린트 18건, 첫 인용 순 정렬 및 DOI 전수 검증).
   - **수식·코드·데이터 정합 교정**:
     - 식 (10) wave-kick의 $-$ 부호 및 $\Delta\vec{Y}_{ij}$ 정규화 복원, `sheared_background` Brinkmann 고유값 크기 $[0, 0.625]$($u \approx 0.087$ 영점) 및 $q=4$ 밀도비 $11.7{:}1$ 정정.
     - Sec. 4 관측기 구조 가정 4종 명시, Stage 1 미세 마진(`1.5e-6 -> 1.5e-8`)·`N >= 8192` 우선순위, Stage 2 12-점 Gauss–Legendre 구적 오차(`< 10^{-5}` at $q=4$), Stage 4 $W^2$-WLS 식·고정 `z_i` phase-only 스캔·`p7[6]` 횡방향 $Y_2$ 부스트 축을 동결 코드 그대로 기술.
     - `184` blind 스펙트럼(`184/184` `v=0`, `tip_min >= 2.01e-4`)과 `18` truth-assisted Brinkmann 계곡 프로브(`18/18` `v_proj=0`, `u_rms` = 등각 영좌표 잔차 $a_{\mathrm{rms}}$) 엄밀 분리.
   - **보수적·투명한 통계 기술**:
     - Brinkmann 계곡 지수 $\gamma_{\mathrm{val}} = 0.761 \pm 0.020$ (SE; 95% CI $[0.719, 0.804]$, `mean 97.8% / min 96.9%` 3차 설명력, `18/18` `120–300` 현 위반)을 유한-$N$ 실증 결과로 보수적 기술.
     - `G6` 사전등록 기울기 `+0.346 ± 0.030` (SE; CI `[+0.287, +0.405]`)가 $\gamma_{\mathrm{val}}$ 예측(`+0.300`)과 $\gamma=1$ 점근값(`+0.419`) 사이에 놓임을 정직하게 설명(`W4->W16`, `W8->W16`은 사후 탐색 민감도로 구분).
     - 약집속 `W16_q1`($0.61\,\ell_{\mathrm{phys}}$) 분리도 `+1.183` (양측 Welch $p = 2.2\times 10^{-5}$), `17/22` 고정, `13/22` 검출(`Z_scan in {2.56, 2.69, 3.16, 3.43}` 중 1건만 전체 귀무 최댓값 `3.26` 초과, 2건은 `N16_q1` 최댓값 `3.14` 초과), 종합 판정 `MIXED_OR_FAIL`(`17/20`, `G4a/G4b` 경계 통과 대칭 병기) 및 `S4` 수동 중단 vs `S4b/S4c` 자동 `G0` 중단 이력을 초록·본문·부록 A에 일관 공시.
3. **고품질 벡터 그림 4종 (`Fig1.pdf`–`Fig4.pdf`) 데이터 직접 연동 및 시각 검수**:
   - `make_figures.py`의 모든 주석·배수·최댓값(`S3` `3.21–6.75`, `512x`, `120–300`, `3.26`, `+0.362`, `0/82`)을 동결 JSON에서 직접 계산하고, `Fig1a` shot-noise floor 라벨·`Fig1b` $a_{\mathrm{rms}}$ 라벨·`Fig2a` `[+0.30, +0.42]` 휴리스틱 대역·`Fig4a` `unlocked subthreshold` 라벨을 반영.
4. **투고 패키지 빌드 검증 (`CQG` 단일 수신처)**:
   - `cover_letter.md`를 *Classical and Quantum Gravity* 단일 저널로 확정.
   - `build_submission.py`에 지수 괄호 보존(`^(1/4)`, `^(-gamma_val)`), `\gtrsim -> approx. >=`, 선검증·클린 `source/` 스테이징을 반영해 `manuscript.pdf`, `manuscript_source.zip`, `abstract.txt`, `cover_letter.pdf` 무경고 빌드 완료.
