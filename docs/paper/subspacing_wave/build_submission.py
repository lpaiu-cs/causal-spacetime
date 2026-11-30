"""Assemble the submission package for the subspacing gravitational-wave manuscript.

Usage: build_submission.py OUTDIR [TECTONIC]
Compiles manuscript.pdf inside an isolated source/ directory from note.tex and
committed Fig*.pdf files, packages manuscript_source.zip, verifies the ASCII-only
single-file TeX contract and abstract word count, writes abstract.txt, and builds
cover_letter.pdf via pandoc if available.
"""

from __future__ import annotations

import re
import shutil
import subprocess
import sys
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
TECTONIC = Path.home() / "AppData/Local/Programs/tectonic/tectonic.exe"
PLAIN = (
    (r"\\hat\{([a-zA-Z])\}", r"\1_hat"),
    (r"\\hat\s+([a-zA-Z])", r"\1_hat"),
    (r"\\lbar(?![a-zA-Z])", " lambda_bar"),
    (r"\\lphys(?![a-zA-Z])", " l_phys"),
    (r"\\sqrt\{([^}]+)\}", r"sqrt(\1)"),
    (r"\\mathrm\{([^}]+)\}", r"\1"),
    (r"\\text\{([^}]+)\}", r"\1"),
    (r"\\texttt\{([^}]+)\}", r"\1"),
    (r"\\pi(?![a-zA-Z])", " pi"),
    (r"\\alpha(?![a-zA-Z])", " alpha"),
    (r"\\gamma(?![a-zA-Z])", " gamma"),
    (r"\\lambda(?![a-zA-Z])", " lambda"),
    (r"\\omega(?![a-zA-Z])", " omega"),
    (r"\\beta(?![a-zA-Z])", " beta"),
    (r"\\sigma(?![a-zA-Z])", " sigma"),
    (r"\\tau(?![a-zA-Z])", " tau"),
    (r"\\ln(?![a-zA-Z])", " ln"),
    (r"\\nabla(?![a-zA-Z])", " grad"),
    (r"\\infty(?![a-zA-Z])", " inf"),
    (r"\\max(?![a-zA-Z])", " max"),
    (r"\\pm(?![a-zA-Z])", " +/- "),
    (r"\\times(?![a-zA-Z])", " x "),
    (r"\\to(?![a-zA-Z])", " -> "),
    (r"\\gtrsim(?![a-zA-Z])", " >= "),
    (r"\\lesssim(?![a-zA-Z])", " <= "),
    (r"\\leq(?![a-zA-Z])", " <= "),
    (r"\\geq(?![a-zA-Z])", " >= "),
    (r"\\le(?![a-zA-Z])", " <= "),
    (r"\\ge(?![a-zA-Z])", " >= "),
    (r"\\approx(?![a-zA-Z])", " ~ "),
    (r"\\in\b", " in "),
    (r"\\ll(?![a-zA-Z])", " << "),
    (r"\\,", " "),
    (r"\\_", "_"),
    (r"\\%", "%"),
    (r"--", "-"),
    (r"\$", ""),
    (r"[{}]", ""),
    (r"~", " "),
    (r"\\sim", " ~ "),
    (r"\\[a-zA-Z]+", " "),
    (r"([(/|])\s+", r"\1"),
    (r"_\s+", "_"),
    (r"\s+/", "/"),
    (r"\s+", " "),
    (r"\s+([,.;:)\]])", r"\1"),
)


def abstract_text(tex: str) -> str:
    text = tex.split(r"\begin{abstract}")[1].split(r"\end{abstract}")[0]
    for pattern, replacement in PLAIN:
        text = re.sub(pattern, replacement, text)
    return text.strip()


def main(out: str, tectonic: str | Path = TECTONIC) -> None:
    out_path = Path(out).resolve()
    source = out_path / "source"
    source.mkdir(parents=True, exist_ok=True)
    tex = (HERE / "note.tex").read_text(encoding="utf-8")
    if "\\input{" in tex or "\\include{" in tex:
        raise ValueError("note.tex must be a single source file")
    if any(ord(c) > 127 for c in tex):
        raise ValueError("note.tex must be pure ASCII for pdfLaTeX compatibility")
    (source / "main.tex").write_text(tex, encoding="utf-8", newline="\n")

    figs = sorted(HERE.glob("Fig*.pdf"))
    if not figs:
        raise FileNotFoundError(
            "No compiled Fig*.pdf assets found in manuscript directory"
        )
    for fig in figs:
        shutil.copyfile(fig, source / fig.name)

    subprocess.run(
        [str(tectonic), "--outdir", str(out_path), "main.tex"], cwd=source, check=True
    )
    (out_path / "main.pdf").replace(out_path / "manuscript.pdf")
    with zipfile.ZipFile(
        out_path / "manuscript_source.zip", "w", zipfile.ZIP_DEFLATED
    ) as bundle:
        bundle.write(source / "main.tex", "main.tex")
        for fig in figs:
            bundle.write(source / fig.name, fig.name)

    abstract = abstract_text(tex)
    words = len(abstract.split())
    if not 150 <= words <= 250:
        raise ValueError(f"Abstract has {words} words; must stay within 150-250")
    (out_path / "abstract.txt").write_text(
        abstract + "\n", encoding="utf-8", newline="\n"
    )
    if (HERE / "cover_letter.md").exists():
        shutil.copyfile(HERE / "cover_letter.md", out_path / "cover_letter.md")
        if shutil.which("pandoc"):
            subprocess.run(
                [
                    "pandoc",
                    str(HERE / "cover_letter.md"),
                    "-o",
                    str(out_path / "cover_letter.pdf"),
                    f"--pdf-engine={tectonic}",
                    "-V",
                    "papersize=a4",
                    "-V",
                    "geometry:margin=22mm",
                    "-V",
                    "fontsize=11pt",
                    "-V",
                    "pagestyle=empty",
                ],
                check=True,
            )
    print(
        f"abstract words: {words}; figures: {len(figs)}; package written to {out_path}"
    )


if __name__ == "__main__":
    main(*sys.argv[1:3])
