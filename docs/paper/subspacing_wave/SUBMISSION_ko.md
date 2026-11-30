# Sub-2 Causal-Cone Gravitational-Wave Spectroscopy 논문 투고 패키지 (`S4d` 확증본)

## 패키지 생성 방법

```powershell
python docs/paper/subspacing_wave/make_figures.py
python docs/paper/subspacing_wave/build_submission.py outputs/submissions/subspacing-wave-s4d
```

## 전면 개편 및 점검 완료 내역 (`S4d`, `4961db6 -> 6673113 -> 46d5cb5`)

1. **브랜치 동기화 및 동결 무결성 보존**:
   - `codex/subspacing-order-detector`를 `codex/sub2-cone-confirmatory`(`46d5cb5`)로 순수 fast-forward 동기화 완료.
   - `S1`–`S3`, `S4`–`S4d`의 모든 동결 매니페스트(`freeze_manifest.json`) 소스 파일 및 해시 일절 미변경(`13/13` `S4d` SHA-256 일치).
2. **`note.tex` CQG / PRD 자족적 물리 논문 전면 개편**:
   - **미출판 내부 `.md` 인용 전면 제거**: 기존 7건의 저장소 `.md` 참고문헌을 삭제하고, Rosen 인과 관계(Prop. 2.1), exact conformal Minkowski 차트 및 $\mathrm{Beta}(2,2)$ 부피 공식, 통합 스케일링 $\alpha > \max(1/\gamma, 4/(2+\gamma))$, Schwarzian--Brinkmann 3중 변위 소프트 모드와 Route-C 흡수를 논문 본문 내에 자족적으로 유도(참고문헌 15건 전원 peer-reviewed / arXiv).
   - **보수적·정직한 수치 기술**:
     - Brinkmann 곡선 계곡 지수: $\gamma_{\mathrm{val}} = 0.761 \pm 0.020$, 양측 95% CI $[0.719, 0.804]$ ($1.0$ 배제 명시, $1/2$ 바닥 대비 $>13\sigma$, 현 비볼록 `18/18` `120–300` 위반).
     - `S4d` 202건 확증 결과: `202/202` `viols == 0`, 전 귀무 5개 체제 `0/82` 위양성(`max 3.259`, `M_warp` `0/14`, `M_shear` `0/14`), 심층 sub-discreteness `W16_q4`($0.57\,\ell_{\mathrm{phys}}$) `16/16` 검출·고정(분포 겹침 `0`), $\alpha=1.85$ 양(+) 기울기 `+0.346 ± 0.030` (`W4->W16: +0.453`), Poisson-$N$ `W8p_q4` `16/16` 고정, 약집속 `W16_q1`($0.61\,\ell_{\mathrm{phys}}$) 분리도 `+1.183`($p=1.9\times 10^{-5}$)·고정 `17/22`.
     - **부록 A 투명 공시**: 사후 재채점 없이 20개 양측 95% CI 게이트 원문 판정(`17/20` PASS, `MIXED_OR_FAIL`, 3개 경계 미달 `G3a/G3b/G7a.tpr` 원인 해부) 및 `S4`–`S4c`(`54M`–`56M`) `G0` 중단·시드 영구 은퇴 기록 수록.
     - $\alpha = 1.65$($N \le 16{,}384$)의 Route-C 유한-$N$ prefactor 범위 경계 명시.
3. **고품질 벡터 그림 4종 (`Fig1.pdf`–`Fig4.pdf`) 신규 생성 및 시각 검수**:
   - `Fig1`: 정지계 전주기 해상도 위상도(`S3` vs `S4d`, $N = 16{,}384$ 기준 $512\times$·$N = 8{,}192$ 기준 $1{,}024\times$ 절감) 및 Brinkmann 곡선 계곡 스케일링(`V_valley_q4`).
   - `Fig2`: $\alpha = 1.85$ 양(+) 기울기 역전(`G6`) 및 11개 스펙트럼 암 전체 `Z_scan` 분포(`0/82` 귀무 vs `16/16` `W16_q4`).
   - `Fig3`: 맹검 파수 고정 정밀도(`50/50` at $N \ge 8192$) 및 등각 집속도 복원 오차 $\hat{q}-q$.
   - `Fig4`: 약집속 $q=1$ 해부(`Z_mle` vs `Z_scan`) 및 5개 귀무·고정/Poisson-$N$ 생존 곡선.
4. **투고 패키지 빌드 검증**:
   - 순수 ASCII 단일 파일 계약, 초록 단어 수 `150–250` 계약, `tectonic` PDF 무오류 컴파일, `manuscript_source.zip`, `abstract.txt`, `cover_letter.pdf` 빌드 완료.
