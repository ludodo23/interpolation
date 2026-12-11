"""Generate Sphinx validation pages from source tests and trusted CI artifacts."""
import argparse
import pathlib
import re
import xml.etree.ElementTree as ET

ROOT = pathlib.Path(__file__).resolve().parent.parent
DOCS = ROOT / "docs"
parser = argparse.ArgumentParser()
parser.add_argument("--reports", type=pathlib.Path)
parser.add_argument("--sha", default="local")
parser.add_argument("--run-url", default="")
args = parser.parse_args()
lines = ["# Test catalogue / Catalogue des tests", "",
         "Test names below are extracted from Catch2 source declarations. "
         "They describe intended checks, not observed outcomes.", "",
         "Les noms ci-dessous proviennent des déclarations Catch2. "
         "Ils décrivent les vérifications prévues, pas les résultats.", ""]
for path in sorted((ROOT / "tests").rglob("*.cpp")):
    lines += ["## " + path.name, ""]
    names = re.findall(r'TEST_CASE\s*\(\s*"([^"]+)"', path.read_text(encoding="utf-8"))
    lines += ["- " + name for name in names] or ["No literal TEST_CASE declaration detected."]
    lines += [""]
(DOCS / "test_catalogue.md").write_text("\n".join(lines), encoding="utf-8")
lines = ["# CI results / Résultats CI", "", "Source commit: `" + args.sha + "`", ""]
if args.run_url:
    lines += ["[CI workflow / Exécution CI](" + args.run_url + ")", ""]
lines += ["Only JUnit reports from the selected CI run are shown. Missing reports "
          "are not successes. Packaging and build status are available in the workflow.", ""]
for os in ("ubuntu-latest", "windows-latest", "macos-latest"):
    for eigen in ("False", "True"):
        label = f"{os} / Eigen {eigen}"
        lines += ["## " + label, ""]
        folder = args.reports / f"test-results-{os}-eigen-{eigen}" if args.reports else None
        files = sorted(folder.rglob("test-results.xml")) if folder and folder.exists() else []
        if not files:
            lines += ["Not available / Non disponible.", ""]
            continue
        cases = []
        for path in files:
            cases.extend(ET.parse(path).getroot().iter("testcase"))
        def status(case):
            if case.find("failure") is not None or case.find("error") is not None:
                return "Failed"
            if case.find("skipped") is not None:
                return "Skipped"
            return "Passed"
        counts = {s: sum(status(c) == s for c in cases) for s in ("Passed", "Failed", "Skipped")}
        lines += [f"Total: {len(cases)}; passed: {counts['Passed']}; failed: {counts['Failed']}; skipped: {counts['Skipped']}.", "",
                  "| Test | Status | Duration (s) |", "|---|---|---:|"]
        for c in cases:
            name = c.get("name", "").replace("|", "&#124;").replace("\n", " ")
            lines.append(f"| {name} | {status(c)} | {c.get('time', '—')} |")
        lines += [""]
(DOCS / "test_results.md").write_text("\n".join(lines), encoding="utf-8")
