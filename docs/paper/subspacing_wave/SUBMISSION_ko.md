# Rapidly oscillating wave detector 논문 투고 준비 기록 (`S3` + post-`R3` 감사)

## 패키지 생성 방법

```powershell
python docs/paper/subspacing_wave/make_figures.py
python docs/paper/subspacing_wave/build_submission.py outputs/submissions/subspacing-wave-final
```

## 최종 점검 완료 내역 (`S1 -> S2 -> S3` + post-`R3`)

1. `note.tex` 전 절 전면 개정 (3자 독립 검토 Round-2 지적 전항 반영):
   - 좌표 환산 파장 $\bar\lambda_u = 1/r$·정지계 $\bar\lambda_{\mathrm{rest}} = \sqrt{2}/r$·전주기 $2\pi/r$ 구분(`W1` 정지계 `1.073`, `W2..W4` `0.851->0.511`), $\cosh(2\beta) = \sqrt{1+4q/r^2}$ 물리 체적 보정(`X_weyl_q1_r2`: `31.43`, 정지계 `44.45`), 변형률 $t$ 및 무차원 곡률 $T^2 C_{\mathrm{peak}}$ 병기.
   - `S1`(`36e551a`, 16/18) $\to$ `S2`(`4192369 -> 022166c`, 20/20, $\rho>4.5$ 클램프) $\to$ **`S3`(`0be0673 -> b1c1f58 -> 05794da`, Neutral $\mathrm{C}^1$ $\tau=3.0$, `28/28` 전수 `CONFIRMED` = 27개 양측 95% CI 게이트 + `G0`)** 및 post-`R3` `whittle_converged` 재감사(`163/163` 수렴, 최대 KKT 기울기 `4.71e-7`, 판정 변화 `0건`)·`Gamma(2,2)` Eq. (11) `b ln` 식 정정 수록.
   - 오명세 등방성 왜곡 대조군(`M_warp_q4`/`M_warp_q1`, NEC $R_{uu}>2.17$, `0/36`) 외에 비진동 spin-2 전단 바일 대조군(`sheared_background`, `M_shear_q4`, `n=18`, NEC $>7.97$, `2/18` 경계 초과·평균 `Z_max=2.081`) 및 `W_r192` 탐색 전이(`2/4` at $2^{23} \to 2/2$ at $2^{24}$) 수록.
   - 동일 $(q=1, N=2^{23})$ 크로스오버가 축소 `2048`-pool 단일-start 비공유공분산 Weyl 기준선(`intrinsic_weyl_joint`)과 비교됨을 초록·본문·표·커버레터에 일관 명시.
   - 3절 `U2` 정규화 갭(`4.45x..223x`), 1+1D tip-fixing $\mathrm{PSL}(2,\mathbb{R})\times\mathrm{PSL}(2,\mathbb{R})$ 생성자 표현, replica 표본 통계 정확치 및 부록 A(`oraclebarrier` 미감사 상태 포함) 정정 완료.
2. `weyl_note/note.tex` 4건 교정 완료: 초록 `nominal`, 결론부 시험 대상 한정, `T/3` 창 `0.892 (0.887 at T/2)` 및 $Q\approx 15.0$ 이동 대조군 미결 사항 명시, `kambor` 논문 페이지번호(`025008`) 교정.
3. 초록 단어 수 `150-250` 및 순수 ASCII 계약 (`build_submission.py`) + `Fig1..3.pdf` 재생성·빌드 검증 완료.
