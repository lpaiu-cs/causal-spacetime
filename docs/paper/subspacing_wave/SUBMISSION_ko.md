# Sub-2 Causal-Cone Gravitational-Wave Spectroscopy 논문 투고 패키지 (*Physical Review D*, `S4d` 확증본)

## 투고 대상 및 형식
- **대상 학술지**: *Physical Review D* (APS, Regular Article, 구독형 무료 경로 — 유료 Open Access APC 미선택)
- **권장 섹션 / PhySH**: General Relativity and Gravitation / Quantum Gravity (`Causal sets`, `Gravitational waves`, `Quantum gravity`)
- **원고 클래스**: APS `revtex4-2` (`[aps,prd,reprint,superscriptaddress,nofootinbib,nobibnotes,floatfix,amsmath,amssymb]`), 2단 저널 조판, 순수 ASCII 단일 소스 `main.tex` + `Fig1–4.pdf`

## 패키지 생성 방법

```powershell
python docs/paper/subspacing_wave/make_figures.py
python docs/paper/subspacing_wave/build_submission.py outputs/submissions/subspacing-wave-s4d
```

생성 산출물(`outputs/submissions/subspacing-wave-s4d/`):
- `manuscript.pdf`: REVTeX 4.2 `reprint` 2단 PRD 조판 PDF
- `manuscript_source.zip`: 단일 `main.tex` + 벡터 그림 `Fig1.pdf`–`Fig4.pdf` (APS 포털 업로드용)
- `abstract.txt`: 포털 입력용 순수 텍스트 초록 (202단어, APS 상한 500단어 이내)
- `cover_letter.pdf` / `cover_letter.md`: US Letter 1쪽 PRD 커버레터

## PRD 포털 제출 체크리스트
1. **원고 업로드**: `manuscript_source.zip` 업로드 후 APS 서버 pdfLaTeX 컴파일 결과(Table I–II, Fig. 1–4, 2단 수식, 참고문헌 19편) 확인.
2. **구독 경로 확인**: Open Access(유료 APC) 미선택, 표준 구독형 투고 선택.
3. **추천 심사자(선택·권장)**: 인과집합론·Weyl 곡률 현역 연구자 3~5명(예: L. Bombelli, S. Surya, F. Dowker, Y. Yazdi, N. Ibrahim, N. Madsen 등 이해충돌 없는 범위).
4. **동결 무결성 (`S4d`, `4961db6 -> 6673113 -> 46d5cb5`)**: 모든 동결 파일(`docs/prereg/`, `docs/paper/subspacing_wave/data/`, `experiments/exploratory/`, `experiments/subspacing_s4d_confirmatory.py`, `experiments/check_subspacing_s4d_confirmatory.py`, `tests/test_subspacing_s4d_confirmatory.py`, `pyproject.toml`) 변경 `0`바이트 보존, 공개 저장소 `https://github.com/lpaiu-cs/causal-spacetime` 접근 가능 확인.
