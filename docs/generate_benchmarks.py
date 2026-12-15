"""Generate bilingual benchmark tables from validated same-revision CSV evidence."""
import argparse
import csv
import itertools
import math
from pathlib import Path

FIELDS = "grid order knots queries strategy operation repetitions median_ns min_ns max_ns".split()
EXPECTED = {
    (grid, order, str(n), str(q), strategy, operation)
    for grid, order, n, q, operation in itertools.product(
        ("uniform", "nonuniform"), ("ascending", "descending", "shuffled"),
        (65, 1025, 4097), (1025, 16385), ("construct_search", "find", "scalar", "batch"))
    for strategy in (("binary", "cached", "uniform") if grid == "uniform" else ("binary", "cached"))
}


def load_evidence(directory, sha):
    if (directory / "sha.txt").read_text(encoding="utf-8-sig").strip() != sha:
        raise ValueError("Benchmark revision mismatch")
    environment = (directory / "environment.txt").read_text(encoding="utf-8").strip()
    if not environment:
        raise ValueError("Missing benchmark environment")
    rows = {}
    with (directory / "benchmarks.csv").open(newline="", encoding="utf-8") as stream:
        reader = csv.DictReader(stream)
        if reader.fieldnames != FIELDS:
            raise ValueError("Unexpected benchmark CSV schema")
        for row in reader:
            key = tuple(row[f] for f in FIELDS[:6])
            if key not in EXPECTED or key in rows or row["repetitions"] != "9":
                raise ValueError(f"Unexpected or duplicate benchmark: {key}")
            median, low, high = (float(row[f]) for f in FIELDS[7:])
            if not all(math.isfinite(v) and v > 0 for v in (median, low, high)) or not low <= median <= high:
                raise ValueError(f"Invalid timing: {key}")
            rows[key] = (median, low, high)
    if rows.keys() != EXPECTED:
        raise ValueError(f"Missing benchmark cases: {EXPECTED - rows.keys()}")
    return rows, environment


def render(rows, environment, sha, url, lang):
    fr = lang == "fr"
    lines = ["## Résultats mesurés" if fr else "## Measured results", "",
             f"Revision: `{sha}`", "",
             f"[{'Exécution CI et données brutes' if fr else 'CI run and raw evidence'}]({url})", "",
             ("Runner partagé : résultats indicatifs, sans garantie de latence. Médiane [minimum, maximum] de neuf répétitions après échauffement."
              if fr else "Shared runner: indicative results, not latency guarantees. Median [minimum, maximum] of nine repetitions after warmup."), ""]
    for grid, order in itertools.product(("uniform", "nonuniform"), ("ascending", "descending", "shuffled")):
        labels = {"uniform":"uniforme", "nonuniform":"non uniforme", "ascending":"croissant", "descending":"décroissant", "shuffled":"mélangé"}
        lines += [f"### {labels[grid]} / {labels[order]}" if fr else f"### {grid} / {order}", ""]
        for operation in ("construct_search", "find", "scalar", "batch"):
            unit = ("ns/objet" if fr else "ns/object") if operation == "construct_search" else ("ns/requête" if fr else "ns/query")
            lines += [f"**{operation} ({unit})**", "",
                      "| " + ("Nœuds | Requêtes" if fr else "Knots | Queries") + " | Binary | Cached | Uniform |",
                      "| ---: | ---: | ---: | ---: | ---: |"]
            for n, q in itertools.product((65,1025,4097),(1025,16385)):
                cells = [str(n), str(q)]
                for strategy in ("binary","cached","uniform"):
                    v = rows.get((grid,order,str(n),str(q),strategy,operation))
                    cells.append(f"{v[0]:.3g} [{v[1]:.3g}, {v[2]:.3g}]" if v else "—")
                lines.append("| " + " | ".join(cells) + " |")
            lines.append("")
    lines += ["### Environnement" if fr else "### Environment", "", "```text", environment, "```", ""]
    return "\n".join(lines)



def plot_results(rows, output, lang):
    """Log-log scaling with observed min/max envelopes, not confidence intervals."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fr = lang == "fr"
    figures = output / "figures"
    figures.mkdir(parents=True, exist_ok=True)
    blocks = []
    for grid, operation in itertools.product(("uniform", "nonuniform"), ("find", "scalar", "batch", "construct_search")):
        fig, axes = plt.subplots(1, 3, figsize=(10, 3.5), sharey=True)
        for ax, order in zip(axes, ("ascending", "descending", "shuffled")):
            for strategy, color in zip(("binary", "cached", "uniform"), ("#0072B2", "#D55E00", "#009E73")):
                if grid == "nonuniform" and strategy == "uniform":
                    continue
                for q, style in ((1025, "--"), (16385, "-")):
                    ns = (65, 1025, 4097)
                    values = [rows[(grid, order, str(n), str(q), strategy, operation)] for n in ns]
                    med, low, high = zip(*values)
                    ax.plot(ns, med, marker="o", linestyle=style, color=color, label=f"{strategy}, {q}")
                    ax.fill_between(ns, low, high, color=color, alpha=0.10)
            ax.set_xscale("log")
            ax.set_yscale("log")
            ax.set_title({"ascending":"Croissant","descending":"Décroissant","shuffled":"Mélangé"}[order] if fr else order)
            ax.set_xlabel("Nœuds" if fr else "Knots")
            ax.grid(True, which="major", alpha=.25)
        axes[0].set_ylabel(("ns/objet" if fr else "ns/object") if operation == "construct_search" else ("ns/requête" if fr else "ns/query"))
        handles, labels = axes[0].get_legend_handles_labels()
        fig.legend(handles, labels, loc="lower center", ncol=3, fontsize=8)
        fig.tight_layout(rect=(0, .15, 1, 1))
        name = f"benchmark-{lang}-{grid}-{operation}.svg"
        fig.savefig(figures / name, bbox_inches="tight")
        plt.close(fig)
        caption = (f"{grid}, {operation} : médianes et enveloppes minimum–maximum." if fr else
                   f"{grid}, {operation}: medians and minimum–maximum envelopes.")
        blocks.append(f"```{{figure}} figures/{name}\n:alt: {caption}\n\n{caption}\n```\n")
    return "\n".join(blocks)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reports", type=Path, required=True)
    parser.add_argument("--sha", required=True)
    parser.add_argument("--run-url", required=True)
    parser.add_argument("--output", type=Path, default=Path(__file__).resolve().parent)
    args = parser.parse_args()
    rows, environment = load_evidence(args.reports, args.sha)
    for lang in ("en","fr"):
        (args.output / f"benchmark_results_{lang}.md").write_text(
            render(rows, environment, args.sha, args.run_url, lang) + "\n" +
            ("## Courbes de performance\n\n" if lang == "fr" else "## Performance curves\n\n") +
            plot_results(rows, args.output, lang), encoding="utf-8")


if __name__ == "__main__":
    main()
