"""Stage equivalent source paths and build two independent Sphinx sites."""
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
            (stage / dest).write_text(text, encoding="utf-8")
        env = dict(os.environ, DOC_LANGUAGE=lang)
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
