# Rapidly oscillating wave detector 논문 투고 준비 기록 (`S3`)

## 패키지 생성 방법

```powershell
python docs/paper/subspacing_wave/make_figures.py
python docs/paper/subspacing_wave/build_submission.py outputs/submissions/subspacing-wave-final
```

## 최종 점검 완료 내역 (`S1 -> S2 -> S3`)

1. `note.tex` 전 절 전면 개정:
   - 환산 파장 $\bar\lambda = 1/r$ 대 전주기 $2\pi/r$, 다이아몬드 고유시간 $T = \sqrt{2}$, 실제 체적 간격 $\ell_{\mathrm{phys}} = (V_{\mathrm{phys}}/N)^{1/4}$ 명시 및 전 팔 물리 축척 표 수록.
   - `S1`(`36e551a`, 16/18, `W3` 8/20 공개 포함) $\to$ `S2`(`4192369 -> 022166c`, 20/20, $\rho>4.5$ 천장 압착 공개) $\to$ **`S3`(`0be0673 -> b1c1f58 -> 05794da`, Neutral $\mathrm{C}^1$ $\tau=3.0$, 28/28 전수 `CONFIRMED`)** 순차 검증 완료.
   - 오명세 비파동 곡률 대조군(`M_warp_q4`/`M_warp_q1`, 0/36 오검출), 확장 전선 `W4`(`r=160, 2^23`, 25/28 검출), 동일 $(q=1, N=2^{23})$ 크로스오버, 전체 7개 파동 팔 주파수 빈 히스토그램·부호 편향($\hat{q}-q$)·정밀 일치 수 반영.
   - 3절 `U2` 정규화 갭($\lambda_{\min}^\perp/\lambda_{\mathrm{med}}$) 및 $1+1$D 무한차원 등각 재매개변수화 교정·탐색적 한정 명시.
   - 부록 A에 `(4/3, 2)` 점근 증명 5편(명제·보조정리·정리) 자체 완결 요약 수록 및 `AI Use Disclosure` 양 논문 통일.
2. 초록 단어 수 `150-250` 및 순수 ASCII 계약 (`build_submission.py`) 자동 검증 완료.
3. `Fig1.pdf`, `Fig2.pdf`, `Fig3.pdf` vector PDF 재생성 (`docs/paper/subspacing_wave/data/*.json` 추적 입력만 사용) 및 시각 검수 완료.
4. `cover_letter.md`, `cover_letter.pdf`, `manuscript.pdf`, `manuscript_source.zip`, `abstract.txt` 패키지 빌드 검증 완료.
