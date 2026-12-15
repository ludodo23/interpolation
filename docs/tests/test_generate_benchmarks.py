import csv
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from generate_benchmarks import EXPECTED, FIELDS, load_evidence, render, plot_results


@pytest.fixture
def evidence(tmp_path):
    (tmp_path / "sha.txt").write_text("revision\n", encoding="utf-8")
    (tmp_path / "environment.txt").write_text("test environment", encoding="utf-8")
    rows = [list(key) + ["9", "2", "1", "3"] for key in sorted(EXPECTED)]
    return tmp_path, rows


def write_rows(directory, rows):
    with (directory / "benchmarks.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(FIELDS)
        writer.writerows(rows)


def test_complete_evidence(evidence):
    directory, rows = evidence
    write_rows(directory, rows)
    data, environment = load_evidence(directory, "revision")
    assert len(data) == 360
    for lang in ("en", "fr"):
        page = render(data, environment, "revision", "https://example.com/run", lang)
        assert page.splitlines().count("| ---: | ---: | ---: | ---: | ---: |") == 24
        assert "test environment" in page
        assert "2 [1, 3]" in page


@pytest.mark.parametrize("kind", ["missing", "duplicate", "unexpected", "repetitions",
                                  "nan", "inf", "zero", "negative", "unordered"])
def test_invalid_evidence(evidence, kind):
    directory, rows = evidence
    if kind == "missing":
        rows.pop()
    elif kind == "duplicate":
        rows.append(rows[0])
    elif kind == "unexpected":
        rows[0][4] = "unknown"
    elif kind == "repetitions":
        rows[0][6] = "3"
    else:
        rows[0][7] = {"nan":"nan", "inf":"inf", "zero":"0", "negative":"-1", "unordered":"4"}[kind]
    write_rows(directory, rows)
    with pytest.raises(ValueError):
        load_evidence(directory, "revision")


def test_revision_mismatch(evidence):
    directory, rows = evidence
    write_rows(directory, rows)
    with pytest.raises(ValueError, match="revision"):
        load_evidence(directory, "other")


def test_empty_environment(evidence):
    directory, rows = evidence
    write_rows(directory, rows)
    (directory / "environment.txt").write_text("", encoding="utf-8")
    with pytest.raises(ValueError, match="environment"):
        load_evidence(directory, "revision")


def test_plot_generation(evidence):
    directory, rows = evidence
    write_rows(directory, rows)
    data, _ = load_evidence(directory, "revision")
    for lang in ("en", "fr"):
        page = plot_results(data, directory, lang)
        assert page.count("```{figure}") == 8
        files = list((directory / "figures").glob(f"benchmark-{lang}-*.svg"))
        assert len(files) == 8
        assert all("<svg" in path.read_text(encoding="utf-8") for path in files)
