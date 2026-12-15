"""Synthetic evidence is used only in isolated temporary test directories."""
import json
from pathlib import Path
import shutil
import subprocess
import sys
import xml.etree.ElementTree as ET

import pytest

SCRIPT = Path(__file__).resolve().parents[1] / "generate_validation.py"
SHA = "synthetic-test-revision"


@pytest.fixture
def evidence(tmp_path):
    docs = tmp_path / "docs"
    docs.mkdir()
    shutil.copyfile(SCRIPT, docs / SCRIPT.name)
    reports = tmp_path / "reports"
    root = ET.Element("Catch2TestRun")
    for names, ns, theory, threshold in [
        (["Linear"], [4, 8, 16], 2, 1.8),
        (["Quadratic"], [4, 8, 16], 3, 2.7),
        (["CubicHermite", "TensorCubicHermite"], [4, 8, 16], 4, 3.8),
        (["QuinticHermite", "TensorQuinticHermite"], [4, 8, 16], 6, 5.5),
        (["TensorLagrange"], [4, 8, 16, 32], 3, 2.7),
        (["ReconstructedCubicHermite"], [8, 16, 32], 3, 2.7),
        (["ReconstructedQuinticHermite"], [8, 16, 32], 5, 4.5),
        (["ClampedSpline", "NotAKnotSpline", "NaturalSpline", "PeriodicSpline"],
         [8, 16, 32], 4, 3.5),
    ]:
        for name in names:
            for n in ns:
                order = "" if n == ns[0] else str(theory)
                ET.SubElement(root, "Info").text = (
                    f"SCIENTIFIC_CONVERGENCE,{name},{n},{n**(-theory)},{theory},{threshold},{order}")
    for h in (.1, .01, .001, .0001):
        ET.SubElement(root, "Info").text = f"SCIENTIFIC_CONDITIONING,{h},{.5/h},{.5/h}"
    ET.SubElement(root, "OverallResults", successes="100", failures="0")
    for os in ("ubuntu-latest", "windows-latest", "macos-latest"):
        for eigen in ("False", "True"):
            folder = reports / f"test-results-{os}-eigen-{eigen}"
            folder.mkdir(parents=True)
            ET.ElementTree(root).write(folder / "scientific-results.xml")
            (folder / "scientific-sha.txt").write_text(SHA)
            (folder / "test-results.xml").write_text('<testsuite><testcase name="synthetic"/></testsuite>')
    return docs, reports, reports / "test-results-ubuntu-latest-eigen-False" / "scientific-results.xml"


def run(evidence, strict=True, coverage=None):
    docs, reports, _ = evidence
    args = [sys.executable, str(docs / SCRIPT.name), "--reports", str(reports), "--sha", SHA]
    if strict:
        args.append("--require-reports")
    if coverage is not None:
        args.extend(['--coverage', str(coverage), '--require-coverage'])
    return subprocess.run(args, capture_output=True, text=True)


def test_complete_evidence(evidence):
    result = run(evidence)
    assert result.returncode == 0, result.stderr
    docs = evidence[0]
    figures = list((docs / "figures").glob("*.svg"))
    assert len(figures) == 24
    for figure in figures:
        root = ET.parse(figure).getroot()
        assert root.tag == "{http://www.w3.org/2000/svg}svg"
        assert root.findall("{http://www.w3.org/2000/svg}polyline")
    assert SHA in (docs / "test_results.md").read_text(encoding="utf-8")


@pytest.mark.parametrize("fault, expected", [
    ("missing", "Missing required report"),
    ("corrupt", "ParseError"),
    ("revision", "revision mismatch"),
    ("failed", "missing successful overall result"),
    ("empty", "missing successful overall result"),
    ("incomplete", "Incomplete scientific convergence"),
    ("nan", "Invalid convergence record"),
    ("infinite", "Invalid convergence record"),
    ("order", "Invalid observed convergence"),
    ("below_threshold", "Invalid observed convergence"),
    ("duplicate", "Conflicting convergence records"),
    ("conditioning", "Invalid conditioning amplification"),
    ("missing_conditioning", "Incomplete conditioning report"),
])
def test_reject_invalid_evidence(evidence, fault, expected):
    path = evidence[2]
    tree = ET.parse(path)
    root = tree.getroot()
    first, second = root.findall("Info")[:2]
    if fault == "missing":
        path.unlink()
    elif fault == "corrupt":
        path.write_text("<broken")
    elif fault == "revision":
        path.with_name("scientific-sha.txt").write_text("wrong")
    else:
        if fault == "failed":
            root.find("OverallResults").set("failures", "1")
        elif fault == "empty":
            root.find("OverallResults").set("successes", "0")
        elif fault == "incomplete":
            root.remove(first)
        elif fault in ("nan", "infinite"):
            fields = first.text.split(",")
            fields[3] = "nan" if fault == "nan" else "inf"
            first.text = ",".join(fields)
        elif fault == "order":
            second.text = second.text.rsplit(",", 1)[0] + ",3"
        elif fault == "below_threshold":
            second.text = "SCIENTIFIC_CONVERGENCE,Linear,8,0.03125,2,1.8,1"
        elif fault == "duplicate":
            ET.SubElement(root, "Info").text = "SCIENTIFIC_CONVERGENCE,Linear,4,0.125,2,1.8,"
        elif fault in ("conditioning", "missing_conditioning"):
            node = next(n for n in root.findall("Info") if n.text.startswith("SCIENTIFIC_CONDITIONING"))
            if fault == "conditioning":
                node.text = "SCIENTIFIC_CONDITIONING,0.1,5,6"
            else:
                root.remove(node)
        tree.write(path)
    result = run(evidence)
    assert result.returncode != 0
    assert expected in result.stderr


def test_local_preview_allows_missing_reports(evidence):
    evidence[2].unlink()
    result = run(evidence, strict=False)
    assert result.returncode == 0, result.stderr
    assert "Not available / Non disponible" in (evidence[0] / "test_results.md").read_text(encoding="utf-8")


@pytest.fixture
def coverage(tmp_path):
    folder = tmp_path / "coverage"
    folder.mkdir()
    (folder / "coverage-sha.txt").write_text(SHA)
    raw = dict(line_covered=80, line_total=100, function_covered=9,
               function_total=10, branch_covered=50, branch_total=100)
    filtered = dict(raw, branch_covered=45, branch_total=75)
    for name, report in (("coverage-summary.json", raw), ("coverage-filtered.json", filtered)):
        (folder / name).write_text(json.dumps(report))
    return folder


def test_publish_coverage(evidence, coverage):
    result = run(evidence, coverage=coverage)
    assert result.returncode == 0, result.stderr
    page = (evidence[0] / "test_results.md").read_text(encoding="utf-8")
    assert "| Raw branches / Branches brutes | 50 | 100 | 50.0% |" in page
    assert "| Filtered branches / Branches filtrées | 45 | 75 | 60.0% |" in page


@pytest.mark.parametrize("fault, expected", [
    ("missing", "Missing required coverage artifact"),
    ("revision", "Coverage revision mismatch"),
    ("invalid", "Invalid coverage counts"),
    ("inconsistent", "Inconsistent coverage counts"),
    ("branches", "Inconsistent filtered branch counts"),
])
def test_reject_invalid_coverage(evidence, coverage, fault, expected):
    if fault == "missing":
        shutil.rmtree(coverage)
    elif fault == "revision":
        (coverage / "coverage-sha.txt").write_text("wrong")
    else:
        path = coverage / "coverage-filtered.json"
        report = json.loads(path.read_text())
        if fault == "invalid":
            report["line_covered"] = 101
        elif fault == "inconsistent":
            report["line_covered"] = 79
        else:
            report["branch_covered"] = 51
        path.write_text(json.dumps(report))
    result = run(evidence, coverage=coverage)
    assert result.returncode != 0
    assert expected in result.stderr
