"""Assemble the submission package for the subspacing gravitational-wave manuscript.

Usage: build_submission.py OUTDIR [TECTONIC]
Validates the ASCII-only single-file TeX contract, required figure list, and
abstract word count (150-250 words) before compiling manuscript.pdf inside a clean
isolated source/ directory, packaging manuscript_source.zip, writing abstract.txt,
and building cover_letter.pdf via pandoc if available.
"""

from __future__ import annotations

import re
import shutil
import subprocess
import sys
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
DEFAULT_TECTONIC = Path.home() / "AppData/Local/Programs/tectonic/tectonic.exe"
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
    (r"\\gtrsim(?![a-zA-Z])", " approx. >= "),
    (r"\\lesssim(?![a-zA-Z])", " approx. <= "),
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
    (r"\\\{", "LBRACE"),
    (r"\\\}", "RBRACE"),
    (r"\^\{([^}]+)\}", r"^(\1)"),
    (r"\$", ""),
    (r"[{}]", ""),
    (r"LBRACE", "{"),
    (r"RBRACE", "}"),
    (r"~", " "),
    (r"\\sim", " ~ "),
    (r"\\[a-zA-Z]+", " "),
    (r"([(/|])\s+", r"\1"),
    (r"\^\(\s*-\s+", r"^(-"),
    (r"\^\(\s+", r"^("),
    (r"_\s+", "_"),
    (r"\s+/", "/"),
    (r"\s+", " "),
    (r"\s+([,.;:)\]])", r"\1"),
)


def _resolve_tectonic(tectonic: str | Path | None) -> Path:
    if tectonic is not None:
        return Path(tectonic)
    found = shutil.which("tectonic")
    if found:
        return Path(found)
    return DEFAULT_TECTONIC


def abstract_text(tex: str) -> str:
    text = tex.split(r"\begin{abstract}")[1].split(r"\end{abstract}")[0]
    for pattern, replacement in PLAIN:
        text = re.sub(pattern, replacement, text)
    return text.strip()


def _required_figures(tex: str) -> list[str]:
    return sorted(set(re.findall(r"\\includegraphics(?:\[[^\]]*\])?\{([^}]+)\}", tex)))


def main(out: str, tectonic: str | Path | None = None) -> None:
    tex = (HERE / "note.tex").read_text(encoding="utf-8")
    if "\\input{" in tex or "\\include{" in tex:
        raise ValueError("note.tex must be a single source file")
    if any(ord(c) > 127 for c in tex):
        raise ValueError("note.tex must be pure ASCII for pdfLaTeX compatibility")

    abstract = abstract_text(tex)
    words = len(abstract.split())
    if not 150 <= words <= 250:
        raise ValueError(f"Abstract has {words} words; must stay within 150-250")

    req_figs = _required_figures(tex)
    if not req_figs:
        raise FileNotFoundError("No \\includegraphics figure references in note.tex")
    figs: list[Path] = []
    for name in req_figs:
        fig_path = HERE / name
        if not fig_path.exists():
            raise FileNotFoundError(f"Referenced figure missing: {fig_path}")
        figs.append(fig_path)

    tectonic_bin = _resolve_tectonic(tectonic)
    out_path = Path(out).resolve()
    out_path.mkdir(parents=True, exist_ok=True)
    source = out_path / "source"
    if source.exists():
        shutil.rmtree(source)
    source.mkdir(parents=True, exist_ok=True)
    (source / "main.tex").write_text(tex, encoding="utf-8", newline="\n")
    for fig in figs:
        shutil.copyfile(fig, source / fig.name)

    subprocess.run(
        [str(tectonic_bin), "--outdir", str(out_path), "main.tex"],
        cwd=source,
        check=True,
    )
    (out_path / "main.pdf").replace(out_path / "manuscript.pdf")
    with zipfile.ZipFile(
        out_path / "manuscript_source.zip", "w", zipfile.ZIP_DEFLATED
    ) as bundle:
        bundle.write(source / "main.tex", "main.tex")
        for fig in figs:
            bundle.write(source / fig.name, fig.name)

    (out_path / "abstract.txt").write_text(
        abstract + "\n", encoding="utf-8", newline="\n"
    )
    cover_pdf = out_path / "cover_letter.pdf"
    if (HERE / "cover_letter.md").exists():
        shutil.copyfile(HERE / "cover_letter.md", out_path / "cover_letter.md")
        pandoc_bin = shutil.which("pandoc")
        if pandoc_bin:
            subprocess.run(
                [
                    pandoc_bin,
                    str(HERE / "cover_letter.md"),
                    "-o",
                    str(cover_pdf),
                    f"--pdf-engine={tectonic_bin}",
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
        elif cover_pdf.exists():
            cover_pdf.unlink()
    print(
        f"abstract words: {words}; figures: {len(figs)}; package written to {out_path}"
    )


if __name__ == "__main__":
    if len(sys.argv) < 2 or len(sys.argv) > 3:
        raise SystemExit("Usage: build_submission.py OUTDIR [TECTONIC]")
    main(*sys.argv[1:3])
