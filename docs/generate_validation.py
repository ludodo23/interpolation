"""Generate Sphinx validation pages from source tests and trusted CI artifacts."""
import argparse
import math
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


# Append scientific evidence to the existing validation page, shared by both manuals.
lines += ["## Scientific convergence / Convergence scientifique", "",
          "Reference / Référence: exp(x), x in [0, 1].",
          "Maximum absolute error sampled at three interior points per cell / "
          "Erreur absolue maximale échantillonnée en trois points intérieurs par maille.", "",
          "Observed order / Ordre observé: log2(E_h / E_(h/2)).", ""]
methods = {"Linear": (2, 1.8), "Quadratic": (3, 2.7),
           "CubicHermite": (4, 3.8), "QuinticHermite": (6, 5.5)}
pattern = re.compile(r"SCIENTIFIC_CONVERGENCE,([A-Za-z]+),(\d+),([^,\s]+),(\d+),([^,\s]+),([^,\s]*)")
for os in ("ubuntu-latest", "windows-latest", "macos-latest"):
    for eigen in ("False", "True"):
        lines += [f"### {os} / Eigen {eigen}", ""]
        folder = args.reports / f"test-results-{os}-eigen-{eigen}" if args.reports else None
        files = sorted(folder.rglob("scientific-results.xml")) if folder and folder.exists() else []
        if not files:
            lines += ["Not available / Non disponible.", ""]
            continue
        if len(files) != 1:
            raise ValueError(f"Ambiguous scientific reports: {folder}")
        path = files[0]
        sha_file = path.with_name("scientific-sha.txt")
        if not sha_file.is_file() or sha_file.read_text(encoding="utf-8-sig").strip() != args.sha:
            raise ValueError(f"Scientific report revision mismatch: {path}")
        root = ET.parse(path).getroot()
        totals = root.find("OverallResults")
        if totals is None or int(totals.get("failures", "-1")) != 0:
            raise ValueError(f"Scientific report missing successful overall result: {path}")
        records = {}
        for node in root.iter("Info"):
            for match in pattern.finditer("".join(node.itertext()).strip()):
                method, n, error, theory, threshold, order = match.groups()
                n, error, theory, threshold = int(n), float(error), int(theory), float(threshold)
                observed = float(order) if order else None
                if (method not in methods or n not in (4, 8, 16)
                    or (theory, threshold) != methods[method]
                    or not math.isfinite(error) or error <= 0
                    or (n == 4) != (observed is None)
                    or (observed is not None and not math.isfinite(observed))):
                    raise ValueError(f"Invalid convergence record: {match.group()}")
                key = (method, n)
                value = (error, theory, threshold, observed)
                if key in records and records[key] != value:
                    raise ValueError(f"Conflicting convergence records: {key}")
                records[key] = value
        if set(records) != {(m, n) for m in methods for n in (4, 8, 16)}:
            raise ValueError(f"Incomplete scientific convergence report: {path}")
        lines += ["| Method / Méthode | n | Error / Erreur | Theory / Théorie | Minimum | Observed / Observé |",
                  "|---|---:|---:|---:|---:|---:|"]
        for method in methods:
            for n in (4, 8, 16):
                error, theory, threshold, observed = records[method, n]
                if observed is not None:
                    computed = math.log2(records[method, n//2][0] / error)
                    if not math.isclose(observed, computed, rel_tol=1e-12, abs_tol=1e-12) or observed < threshold:
                        raise ValueError(f"Invalid observed convergence: {method}, {n}")
                display = "—" if observed is None else f"{observed:.4f}"
                lines.append(f"| {method} | {n} | {error:.8e} | {theory} | {threshold:g} | {display} |")
        lines += [""]
(DOCS / "test_results.md").write_text("\n".join(lines), encoding="utf-8")
