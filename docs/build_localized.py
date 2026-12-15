"""Stage equivalent source paths and build two independent Sphinx sites."""
import argparse
import os
import re
import pathlib
import shutil
import subprocess
import tempfile

root = pathlib.Path(__file__).resolve().parent.parent
docs = root / "docs"
output = docs / "_build" / "html"
if output.exists():
    shutil.rmtree(output)
output.mkdir(parents=True, exist_ok=True)
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--pdf", action="store_true", help="Also compile both PDF manuals (requires latexmk and LuaLaTeX)")
args = parser.parse_args()
failures = []
for lang in ("en", "fr"):
    with tempfile.TemporaryDirectory(dir=root) as tmp:
        stage = pathlib.Path(tmp)
        for name in ("conf.py", "test_catalogue.md", "test_results.md"):
            shutil.copy2(docs / name, stage / name)
        for name in ("figures", "_static"):
            shutil.copytree(docs / name, stage / name)
        mapping = {
            "index.rst": "index_fr.rst" if lang == "fr" else "index.rst",
            "course.md": f"INTERPOLATORS.{lang}.md",
            "api_reference.rst": "api_reference_fr.rst" if lang == "fr" else "api_reference.rst",
            "getting_started.md": "getting_started_fr.md" if lang == "fr" else "getting_started.md",
            "validation.md": "validation_fr.md" if lang == "fr" else "validation.md",
            "benchmarks.md": "benchmarks_fr.md" if lang == "fr" else "benchmarks.md",
        }
        for dest, src in mapping.items():
            text = (docs / src).read_text(encoding="utf-8")
            text = re.sub(r"\[(?:English version|Version française)\]\(INTERPOLATORS\.(?:en|fr)\.md\)\s*·\s*", "", text)
            text = text.replace("INTERPOLATORS.en.md", "course.md").replace("INTERPOLATORS.fr.md", "course.md")
            text = text.replace("api_reference_fr.rst", "api_reference.rst")
            # Cross-language labels are not part of this independent Sphinx domain.
            other = "en" if lang == "fr" else "fr"
            text = re.sub(r":ref:`[^`]*<course-" + other + r"-[^>]+>`\s*·?\s*", "", text)
            text = re.sub(r"\{ref\}`[^`]*<course-" + other + r"-[^>]+>`\s*·?\s*", "", text)
            text = text.replace(" · \n", "\n")
            if lang == "fr":
                text = text.replace("   :no-link:\n", "")
            if dest == "benchmarks.md":
                evidence = docs / f"benchmark_results_{lang}.md"
                if evidence.is_file():
                    text += "\n\n" + evidence.read_text(encoding="utf-8")
                else:
                    text += ("\n\nAucune mesure CI disponible pour cette compilation.\n" if lang == "fr"
                             else "\n\nNo CI benchmark evidence available for this build.\n")
            (stage / dest).write_text(text, encoding="utf-8")
        env = dict(os.environ, DOC_LANGUAGE=lang)
        if args.pdf:
            # LaTeX cannot include SVG directly; convert staged copies only.
            for svg in (stage / "figures").rglob("*.svg"):
                subprocess.run(["rsvg-convert", "-f", "pdf", "-o", str(svg.with_suffix(".pdf")), str(svg)], check=True)
            originals = {source: source.read_text(encoding="utf-8") for source in stage.glob("*.md")}
            for source, content in originals.items():
                source.write_text(content.replace(".svg", ".pdf"), encoding="utf-8")
            latex = docs / "_build" / "latex" / lang
            if latex.exists():
                shutil.rmtree(latex)
            subprocess.run(["sphinx-build", "-n", "-W", "--keep-going", "-b", "latex", str(stage), str(latex)], env=env, check=True)
            name = "interpolation-" + lang
            subprocess.run(["latexmk", "-lualatex", "-interaction=nonstopmode", "-halt-on-error", name + ".tex"], cwd=latex, check=True)
            pdf = latex / (name + ".pdf")
            if not pdf.is_file() or pdf.stat().st_size < 1000:
                raise RuntimeError("Missing or invalid PDF: " + str(pdf))
            for source, content in originals.items():
                source.write_text(content, encoding="utf-8")
            # Link only when the corresponding manual was successfully built.
            with (stage / "index.rst").open("a", encoding="utf-8") as index:
                label = "Télécharger le PDF" if lang == "fr" else "Download PDF"
                index.write("\n\n:download:`" + label + " <" + name + ".pdf>`\n")
            shutil.copy2(pdf, stage / (name + ".pdf"))
            (output / lang).mkdir(parents=True, exist_ok=True)
            shutil.copy2(pdf, output / lang / (name + ".pdf"))
        result = subprocess.run(["sphinx-build", "-n", "-W", "--keep-going", "-b", "html", str(stage), str(output / lang)], env=env, check=False)
        if result.returncode:
            failures.append(lang)
            continue
        for page in ("index", "getting_started", "course", "api_reference", "validation", "test_catalogue", "test_results", "benchmarks"):
            if not (output / lang / (page + ".html")).is_file():
                raise RuntimeError(f"Missing localized page: {lang}/{page}")
        if not (output / lang / "_static" / "language-switch.js").is_file():
            raise RuntimeError(f"Missing language switch: {lang}")
if failures:
    raise SystemExit("Sphinx failed for: " + ", ".join(failures))
(output / "index.html").write_text('<!doctype html><html lang="en"><meta charset="utf-8"><meta http-equiv="refresh" content="0; url=en/index.html"><title>Interpolation</title><a href="en/index.html">English</a> | <a href="fr/index.html">Français</a></html>', encoding="utf-8")

(output / ".nojekyll").touch()
(output / "build-revision.txt").write_text(subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=root, text=True), encoding="utf-8")
