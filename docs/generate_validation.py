"""Generate Sphinx validation pages from source tests and trusted CI artifacts."""
import argparse
import math
import json
import pathlib
import re
import xml.etree.ElementTree as ET

ROOT = pathlib.Path(__file__).resolve().parent.parent
DOCS = ROOT / "docs"
parser = argparse.ArgumentParser()
parser.add_argument("--reports", type=pathlib.Path)
parser.add_argument("--coverage", type=pathlib.Path)
parser.add_argument("--require-coverage", action="store_true")
parser.add_argument("--sha", default="local")
parser.add_argument("--require-reports", action="store_true", help="Require all six CI configurations")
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
lines += ["JUnit and detailed scientific XML reports from the selected CI run are shown. Missing reports "
          "are not successes. Packaging and build status are available in the workflow.", ""]
for os in ("ubuntu-latest", "windows-latest", "macos-latest"):
    for eigen in ("False", "True"):
        label = f"{os} / Eigen {eigen}"
        lines += ["## " + label, ""]
        folder = args.reports / f"test-results-{os}-eigen-{eigen}" if args.reports else None
        files = sorted(folder.rglob("test-results.xml")) if folder and folder.exists() else []
        if not files:
            if args.require_reports:
                raise ValueError(f"Missing required report: {label if folder is None else folder}")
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
          "1D reference / Référence 1D: exp(x), x in [0, 1].",
          "Maximum absolute error sampled at three interior points per cell / "
          "Erreur absolue maximale échantillonnée en trois points intérieurs par maille.", "",
          "Tensor reference / Référence tensorielle: exp(x+y/2), [0,1] × [0,2], nine points per cell / neuf points par maille.", "",
          "Observed order / Ordre observé: log2(E_h / E_(h/2)).", ""]
methods = {"Linear": (2, 1.8), "Quadratic": (3, 2.7),
           "CubicHermite": (4, 3.8), "QuinticHermite": (6, 5.5)}
# SVG uses only the standard library and the existing SVG-to-PDF pipeline.
samples_by_method = {m: (4, 8, 16) for m in methods}
methods["TensorLagrange"] = (3, 2.7)
samples_by_method["TensorLagrange"] = (4, 8, 16, 32)
tensor_hermite_methods = ("TensorCubicHermite", "TensorQuinticHermite")
for method, theory, threshold in zip(tensor_hermite_methods, (4, 6), (3.8, 5.5)):
    methods[method] = (theory, threshold)
    samples_by_method[method] = (4, 8, 16)
reconstructed_methods = ("ReconstructedCubicHermite", "ReconstructedQuinticHermite")
for method, theory, threshold in zip(reconstructed_methods, (3, 5), (2.7, 4.5)):
    methods[method] = (theory, threshold)
    samples_by_method[method] = (8, 16, 32)
spline_methods = ("ClampedSpline", "NotAKnotSpline", "NaturalSpline", "PeriodicSpline")
for method in spline_methods:
    methods[method] = (4, 3.5)
    samples_by_method[method] = (8, 16, 32)


def convergence_svg(records, filename, selected):
    ns = "http://www.w3.org/2000/svg"
    svg = ET.Element("svg", xmlns=ns, viewBox="0 0 760 440", width="760", height="440")
    def add(tag, **attrs):
        return ET.SubElement(svg, tag, {k.replace("_", "-"): str(v) for k, v in attrs.items()})
    def label(x, y, value, **attrs):
        add("text", x=x, y=y, font_family="sans-serif", font_size=12, fill="#222222", **attrs).text = value
    add("rect", x=0, y=0, width=760, height=440, fill="white")
    samples = (32, 16, 8, 4)
    logs = [math.log10(v[0]) for (m, n), v in records.items() if m in selected]
    for method in selected:
        theory, _ = methods[method]
        first = samples_by_method[method][0]
        logs.extend(math.log10(records[method, first][0]) + theory*math.log10(first/n) for n in samples_by_method[method])
    low, high = math.floor(min(logs)), math.ceil(max(logs))
    if high == low:
        high += 1
    def xy(n, log_error):
        return (90 + 390*math.log2(32/n)/3, 350-310*(log_error-low)/(high-low))
    for exponent in range(low, high+1):
        _, y = xy(16, exponent)
        add("line", x1=90, y1=y, x2=480, y2=y, stroke="#dddddd")
        label(80, y+4, f"10^{exponent}", text_anchor="end")
    for n in samples:
        x, _ = xy(n, low)
        add("line", x1=x, y1=40, x2=x, y2=350, stroke="#dddddd")
        label(x, 370, f"1/{n}", text_anchor="middle")
    add("rect", x=90, y=40, width=390, height=310, fill="none", stroke="#444444")
    label(285, 395, "h = 1/n", text_anchor="middle")
    label(90, 25, "Sampled error / Erreur échantillonnée")
    for index, method in enumerate(selected):
        theory, _ = methods[method]
        first = samples_by_method[method][0]
        color = ("#0072b2", "#d55e00", "#009e73", "#882255", "#555555")[index]
        measured = [xy(n, math.log10(records[method, n][0])) for n in reversed(samples_by_method[method])]
        reference = [xy(n, math.log10(records[method, first][0])+theory*math.log10(first/n)) for n in reversed(samples_by_method[method])]
        for points, dash in ((measured, "none"), (reference, "5 4")):
            add("polyline", points=" ".join(f"{x:.3f},{y:.3f}" for x,y in points),
                fill="none", stroke=color, stroke_width=2, stroke_dasharray=dash)
        for x,y in measured:
            add("circle", cx=x, cy=y, r=3, fill=color)
        y = 65+index*32
        add("line", x1=500, y1=y, x2=530, y2=y, stroke=color, stroke_width=2)
        label(538, y+4, f"{method} (p={theory})")
    label(500, 260, "Solid / Plein : measured / mesuré")
    label(500, 280, "Dashed / Tirets : O(h^p)")
    ET.ElementTree(svg).write(filename, encoding="utf-8", xml_declaration=True)

pattern = re.compile(r"SCIENTIFIC_CONVERGENCE,([A-Za-z]+),(\d+),([^,\s]+),(\d+),([^,\s]+),([^,\s]*)")
for os in ("ubuntu-latest", "windows-latest", "macos-latest"):
    for eigen in ("False", "True"):
        lines += [f"### {os} / Eigen {eigen}", ""]
        folder = args.reports / f"test-results-{os}-eigen-{eigen}" if args.reports else None
        files = sorted(folder.rglob("scientific-results.xml")) if folder and folder.exists() else []
        if not files:
            if args.require_reports:
                raise ValueError(f"Missing required report: {label if folder is None else folder}")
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
        if totals is None or int(totals.get("failures", "-1")) != 0 or int(totals.get("successes", "0")) <= 0:
            raise ValueError(f"Scientific report missing successful overall result: {path}")
        records = {}
        for node in root.iter("Info"):
            for match in pattern.finditer("".join(node.itertext()).strip()):
                method, n, error, theory, threshold, order = match.groups()
                n, error, theory, threshold = int(n), float(error), int(theory), float(threshold)
                observed = float(order) if order else None
                if (method not in methods or n not in samples_by_method[method]
                    or (theory, threshold) != methods[method]
                    or not math.isfinite(error) or error <= 0
                    or (n == samples_by_method[method][0]) != (observed is None)
                    or (observed is not None and not math.isfinite(observed))):
                    raise ValueError(f"Invalid convergence record: {match.group()}")
                key = (method, n)
                value = (error, theory, threshold, observed)
                if key in records and records[key] != value:
                    raise ValueError(f"Conflicting convergence records: {key}")
                records[key] = value
        if set(records) != {(m, n) for m in methods for n in samples_by_method[m]}:
            raise ValueError(f"Incomplete scientific convergence report: {path}")
        lines += ["| Method / Méthode | n | Error / Erreur | Theory / Théorie | Minimum | Observed / Observé |",
                  "|---|---:|---:|---:|---:|---:|"]
        for method in methods:
            for n in samples_by_method[method]:
                error, theory, threshold, observed = records[method, n]
                if observed is not None:
                    computed = math.log2(records[method, n//2][0]) - math.log2(error)
                    if not math.isclose(observed, computed, rel_tol=1e-12, abs_tol=1e-12) or observed < threshold:
                        raise ValueError(f"Invalid observed convergence: {method}, {n}")
                display = "—" if observed is None else f"{observed:.4f}"
                lines.append(f"| {method} | {n} | {error:.8e} | {theory} | {threshold:g} | {display} |")
        figure = DOCS / "figures" / f"scientific-convergence-{os}-eigen-{eigen}.svg"
        figure.parent.mkdir(parents=True, exist_ok=True)
        convergence_svg(records, figure, [m for m in methods if m not in spline_methods and m not in tensor_hermite_methods and m not in reconstructed_methods])
        lines += ["", f"![Measured convergence and theoretical slopes / Convergence mesurée et pentes théoriques](figures/{figure.name})", ""]
        spline_figure = figure.with_name("splines-" + figure.name)
        convergence_svg(records, spline_figure, spline_methods)
        lines += ["", "Spline references / Références splines: exp(x) (clamped, not-a-knot), sin(pi*x) (natural), cos(2*pi*x) (periodic).",
                  f"![Spline convergence / Convergence des splines](figures/{spline_figure.name})", ""]
        hermite_figure = figure.with_name("tensor-hermite-" + figure.name)
        convergence_svg(records, hermite_figure, tensor_hermite_methods)
        lines += ["", "Tensor Hermite: exp(x+y/2), exact mixed nodal derivatives / dérivées nodales mixtes exactes.",
                  f"![Tensor Hermite convergence / Convergence Hermite tensorielle](figures/{hermite_figure.name})", ""]
        reconstructed_figure = figure.with_name("reconstructed-hermite-" + figure.name)
        convergence_svg(records, reconstructed_figure, reconstructed_methods)
        lines += ["", "Tensor Hermite: exp(x+y/2), reconstructed nodal derivatives / dérivées nodales reconstruites.",
                  f"![Reconstructed Hermite convergence / Convergence Hermite reconstruite](figures/{reconstructed_figure.name})", ""]
        # Conditioning evidence shares the already verified report and revision.
        conditioning = {}
        for node in root.iter("Info"):
            for match in re.finditer(r"SCIENTIFIC_CONDITIONING,([^,\s]+),([^,\s]+),([^,\s]+)",
                                     "".join(node.itertext()).strip()):
                h, reference, measured = map(float, match.groups())
                if h not in (.1, .01, .001, .0001) or not all(
                    math.isfinite(v) and v > 0 for v in (reference, measured)):
                    raise ValueError(f"Invalid conditioning record: {match.group()}")
                q = .5
                expected = sum(map(abs, ((q-h)*(q-1)/h,
                                         q*(q-1)/(h*(h-1)),
                                         q*(q-h)/(1-h))))
                if not math.isclose(reference, expected, rel_tol=1e-12, abs_tol=0) or not math.isclose(
                    measured, expected, rel_tol=1e-12, abs_tol=0):
                    raise ValueError(f"Invalid conditioning amplification: {match.group()}")
                value = (reference, measured)
                if h in conditioning and conditioning[h] != value:
                    raise ValueError(f"Conflicting conditioning records: {h}")
                conditioning[h] = value
        if set(conditioning) != {.1, .01, .001, .0001}:
            raise ValueError(f"Incomplete conditioning report: {path}")
        lines += ["#### Quadratic conditioning / Conditionnement quadratique", "",
                  "Nodes / Nœuds: 0, h, 1; evaluation / évaluation: x=0.5.",
                  "Perturbation amplitude / Amplitude de perturbation: 1e-6.",
                  "Amplification = absolute output change / input amplitude.",
                  "Amplification = variation absolue de sortie / amplitude d'entrée.", "",
                  "| h | Lebesgue reference / Référence | Measured / Mesuré | Relative discrepancy / Écart relatif |",
                  "|---:|---:|---:|---:|"]
        for h in sorted(conditioning, reverse=True):
            reference, measured = conditioning[h]
            lines.append(f"| {h:g} | {reference:.10g} | {measured:.10g} | {abs(measured-reference)/reference:.3e} |")
        lines += [""]
(DOCS / "test_results.md").write_text("\n".join(lines), encoding="utf-8")


# Coverage is measured separately from the six release configurations.
lines += ["## Code coverage / Couverture du code", ""]
if args.coverage is None or not args.coverage.is_dir():
    if args.require_coverage:
        raise ValueError("Missing required coverage artifact")
    lines += ["Not available / Non disponible.", ""]
else:
    folder = args.coverage
    if (folder / "coverage-sha.txt").read_text(encoding="utf-8-sig").strip() != args.sha:
        raise ValueError("Coverage revision mismatch")
    raw = json.loads((folder / "coverage-summary.json").read_text(encoding="utf-8"))
    filtered = json.loads((folder / "coverage-filtered.json").read_text(encoding="utf-8"))
    lines += ["Linux, GCC, Debug, C++14, Eigen disabled / désactivé; gcovr, include/.", "",
              "Filtered branches exclude throw and unreachable branches / "
              "Branches filtrées : exclusion des branches throw et inaccessibles.", "",
              "Coverage is not a proof of numerical correctness / "
              "La couverture ne prouve pas la correction numérique.", "",
              "| Metric / Mesure | Covered / Couvert | Total | Coverage / Couverture |",
              "|---|---:|---:|---:|"]
    def counts(report, metric):
        covered, total = report[metric + "_covered"], report[metric + "_total"]
        if type(covered) is not int or type(total) is not int or not 0 <= covered <= total or total <= 0:
            raise ValueError("Invalid coverage counts: " + metric)
        return covered, total
    for metric in ("line", "function"):
        if counts(raw, metric) != counts(filtered, metric):
            raise ValueError("Inconsistent coverage counts: " + metric)
    rc, rt = counts(raw, "branch")
    fc, ft = counts(filtered, "branch")
    if fc > rc or ft > rt or ft-fc > rt-rc:
        raise ValueError("Inconsistent filtered branch counts")
    for label, report, metric in (
        ("Lines / Lignes", raw, "line"),
        ("Functions / Fonctions", raw, "function"),
        ("Raw branches / Branches brutes", raw, "branch"),
        ("Filtered branches / Branches filtrées", filtered, "branch"),
    ):
        covered, total = counts(report, metric)
        lines.append(f"| {label} | {covered} | {total} | {100*covered/total:.1f}% |")
    lines += ["", "Detailed reports: CI artifact instrumentation-coverage / "
              "Rapports détaillés : artefact CI instrumentation-coverage.", ""]
(DOCS / "test_results.md").write_text("\n".join(lines), encoding="utf-8")
