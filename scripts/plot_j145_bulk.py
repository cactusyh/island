"""Plot independent replica means against predeclared HMDS property windows."""

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def plot(summary, out):
    groups = summary["groups"]
    fig, axes = plt.subplots(1, 2, figsize=(9, 4.2), constrained_layout=True)
    labels = [f"{r['field'].upper()}\n{r['molecules']} molecules" for r in groups]
    for ax, metric, ylabel, tolerance in zip(
        axes,
        ["density", "hvap_kJ_mol"],
        ["Density (g/cm³)", "Vaporization enthalpy (kJ/mol)"],
        [0.05, 0.10],
        strict=True,
    ):
        reference = groups[0][metric]["reference"]
        ax.axhspan(
            reference * (1 - tolerance),
            reference * (1 + tolerance),
            color="#eeeeee",
            label=f"±{tolerance:.0%} target window",
        )
        ax.axhline(
            reference,
            color="black",
            linestyle="--",
            linewidth=1,
            label="Experimental reference",
        )
        for i, row in enumerate(groups):
            value = row[metric]
            color = "#2878a0" if row["field"] == "pcff" else "#bd602d"
            means = value["replica_means"]
            ax.scatter(
                i + np.linspace(-0.12, 0.12, len(means)),
                means,
                color=color,
                alpha=0.6,
                s=22,
            )
            ax.errorbar(
                i,
                value["mean"],
                yerr=value["replica_standard_error"],
                fmt="s",
                color=color,
                capsize=4,
            )
        ax.set_xticks(range(len(groups)), labels, fontsize=8)
        ax.set_ylabel(ylabel)
        ax.spines[["top", "right"]].set_visible(False)
        ax.legend(frameon=False, fontsize=8, loc="best")
    steps = {r["protocol"]["production_steps"] for r in groups}
    times = {
        r["protocol"]["timestep_fs"] * r["protocol"]["production_steps"] / 1000
        for r in groups
    }
    if len(steps) != 1 or len(times) != 1:
        raise ValueError("Figure requires matched sampling durations")
    fig.suptitle(
        f"HMDS, 298 K; {next(iter(times)):g} ps production per replica", fontsize=12
    )
    qualified = all(
        r[m]["qualified"] for r in groups for m in ("density", "hvap_kJ_mol")
    )
    fig.supxlabel(
        "Dots: independent replicas; squares: mean ± replica SEM.\n"
        + (
            "Qualification criteria met."
            if qualified
            else "Property/sampling qualification criteria NOT met."
        ),
        fontsize=9,
    )
    fig.savefig(out, metadata={"Date": None} if out.suffix == ".svg" else {})
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("summary", type=Path)
    p.add_argument("out", type=Path)
    a = p.parse_args()
    plot(json.loads(a.summary.read_text()), a.out)
