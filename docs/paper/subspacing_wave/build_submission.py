"""Assemble the submission package for the subspacing gravitational-wave manuscript.

Usage: build_submission.py OUTDIR [TECTONIC]
Validates the ASCII-only single-file TeX contract, referenced Fig*.pdf assets,
and abstract word count (150-250 words, failing on any unhandled TeX macro)
inside an isolated temporary staging directory before staged replacement of
OUTDIR with manuscript.pdf, manuscript_source.zip, abstract.txt, and
cover_letter.md / cover_letter.pdf.
"""

from __future__ import annotations

import re
import shutil
import subprocess
import sys
import tempfile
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
    (r"\\times(?![a-zA-Z])", "x"),
    (r"\\to(?![a-zA-Z])", " -> "),
    (r"\\gtrsim(?![a-zA-Z])", " approx. >= "),
    (r"\\lesssim(?![a-zA-Z])", " approx. <= "),
    (r"\\leq(?![a-zA-Z])", " <= "),
    (r"\\geq(?![a-zA-Z])", " >= "),
    (r"\\le(?![a-zA-Z])", " <= "),
    (r"\\ge(?![a-zA-Z])", " >= "),
    (r"\\approx(?![a-zA-Z])", " approx. "),
    (r"\\sim(?![a-zA-Z])", " approx. "),
    (r"\\in\b", " in "),
    (r"\\ll(?![a-zA-Z])", " << "),
    (r"\\,", " "),
    (r"\\_", "_"),
    (r"\\%", "%"),
    (r"\{,\}", ","),
    (r"--", "-"),
    (r"\\\{", "LBRACE"),
    (r"\\\}", "RBRACE"),
    (r"~", " "),
)


def _resolve_tectonic(tectonic: str | Path | None) -> Path:
    if tectonic is not None:
        p = Path(tectonic)
        if not p.exists():
            raise FileNotFoundError(f"Specified tectonic binary not found: {p}")
        return p
    found = shutil.which("tectonic")
    if found:
        return Path(found)
    if DEFAULT_TECTONIC.exists():
        return DEFAULT_TECTONIC
    raise FileNotFoundError(
        "tectonic executable not found on PATH; pass its path as the 2nd CLI arg."
    )


def _unwrap_exponents(text: str) -> str:
    """Convert braced TeX exponents ^{...} to ^(...) handling nested braces."""
    out: list[str] = []
    i = 0
    n = len(text)
    while i < n:
        if text[i] == "^" and i + 1 < n and text[i + 1] == "{":
            depth = 0
            j = i + 1
            while j < n:
                if text[j] == "{":
                    depth += 1
                elif text[j] == "}":
                    depth -= 1
                    if depth == 0:
                        break
                j += 1
            if depth != 0:
                raise ValueError("Unbalanced braces in TeX exponent")
            inner = text[i + 2 : j].replace("{", "").replace("}", "").strip()
            out.append(f"^({inner})")
            i = j + 1
        else:
            out.append(text[i])
            i += 1
    return "".join(out)


def abstract_text(tex: str) -> str:
    text = tex.split(r"\begin{abstract}")[1].split(r"\end{abstract}")[0]
    for pattern, replacement in PLAIN:
        text = re.sub(pattern, replacement, text)
    unknown = sorted(set(re.findall(r"\\[a-zA-Z]+", text)))
    if unknown:
        raise ValueError(
            f"Unhandled LaTeX macro(s) in abstract plain-text conversion: {unknown}"
        )
    text = _unwrap_exponents(text)
    text = text.replace("$", "").replace("{", "").replace("}", "")
    text = text.replace("LBRACE", "{").replace("RBRACE", "}")
    for pat, rep in (
        (r"([(/|])\s+", r"\1"),
        (r"\^\(\s*-\s+", r"^(-"),
        (r"\^\(\s+", r"^("),
        (r"_\s+", "_"),
        (r"\s+/", "/"),
        (r"\s+", " "),
        (r"\s+([,.;:)\]])", r"\1"),
    ):
        text = re.sub(pat, rep, text)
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
    out_path.parent.mkdir(parents=True, exist_ok=True)
    stage_dir = Path(
        tempfile.mkdtemp(prefix=f".{out_path.name}_stage_", dir=out_path.parent)
    )
    try:
        source = stage_dir / "source"
        source.mkdir(parents=True, exist_ok=True)
        (source / "main.tex").write_text(tex, encoding="utf-8", newline="\n")
        for fig in figs:
            shutil.copyfile(fig, source / fig.name)

        subprocess.run(
            [str(tectonic_bin), "--outdir", str(stage_dir), "main.tex"],
            cwd=source,
            check=True,
        )
        (stage_dir / "main.pdf").replace(stage_dir / "manuscript.pdf")
        with zipfile.ZipFile(
            stage_dir / "manuscript_source.zip", "w", zipfile.ZIP_DEFLATED
        ) as bundle:
            bundle.write(source / "main.tex", "main.tex")
            for fig in figs:
                bundle.write(source / fig.name, fig.name)
        shutil.rmtree(source)

        (stage_dir / "abstract.txt").write_text(
            abstract + "\n", encoding="utf-8", newline="\n"
        )
        if (HERE / "cover_letter.md").exists():
            shutil.copyfile(HERE / "cover_letter.md", stage_dir / "cover_letter.md")
            pandoc_bin = shutil.which("pandoc")
            if not pandoc_bin:
                raise FileNotFoundError(
                    "pandoc executable not found on PATH; required for cover_letter.pdf"
                )
            subprocess.run(
                [
                    pandoc_bin,
                    str(HERE / "cover_letter.md"),
                    "-o",
                    str(stage_dir / "cover_letter.pdf"),
                    f"--pdf-engine={tectonic_bin}",
                    "-V",
                    "papersize=letter",
                    "-V",
                    "geometry:margin=20mm",
                    "-V",
                    "fontsize=10.5pt",
                    "-V",
                    "pagestyle=empty",
                ],
                check=True,
            )

        # Atomic swap: keep previous OUTDIR intact until staging completes fully
        backup = out_path.with_name(f".{out_path.name}_prev")
        if backup.exists():
            shutil.rmtree(backup)
        if out_path.exists():
            out_path.replace(backup)
        try:
            stage_dir.replace(out_path)
        except Exception:
            if backup.exists() and not out_path.exists():
                backup.replace(out_path)
            raise
        if backup.exists():
            shutil.rmtree(backup)
    except Exception:
        if stage_dir.exists():
            shutil.rmtree(stage_dir)
        raise

    print(
        f"abstract words: {words}; figures: {len(figs)}; package written to {out_path}"
    )


if __name__ == "__main__":
    if len(sys.argv) < 2 or len(sys.argv) > 3:
        raise SystemExit("Usage: build_submission.py OUTDIR [TECTONIC]")
    main(*sys.argv[1:3])
