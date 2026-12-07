"""Plot archived whole-box diagnostics and accepted staged packing sizes."""

import argparse
import io
import json
import tarfile
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


def read_member(archive, name, *, lines=False):
    with (
        tarfile.open(archive) as tar,
        io.TextIOWrapper(tar.extractfile(name)) as stream,
    ):
        return [json.loads(line) for line in stream] if lines else json.load(stream)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("evidence", type=Path)
    args = parser.parse_args()
    root = args.evidence
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.3), layout="constrained")
    for label, title in (
        ("native", "Original input"),
        ("no-relocation", "disable_movebad"),
    ):
        archive = root / f"{label}-raw.tar.gz"
        rows = read_member(archive, "progress.jsonl", lines=True)
        result = read_member(archive, "results.json")
        with tarfile.open(archive) as tar:
            censored = "operator-stop.json" in tar.getnames()
        status = "operator stopped (censored)" if censored else result["status"]
        axes[0].plot(
            [r["seconds"] / 60 for r in rows],
            [r["best_observed_objective"] for r in rows],
            label=f"{title}: {status}",
        )
        if rows:
            axes[0].scatter(
                rows[-1]["seconds"] / 60,
                rows[-1]["best_observed_objective"],
                marker="x",
            )
    axes[0].set(
        xlabel="Elapsed time (min)",
        ylabel="Best observed PACKMOL objective",
        title="Whole-box diagnostics (same archived input)",
    )
    axes[0].legend(fontsize=7)
    archive = root / "staged-final-raw.tar.gz"
    result = read_member(archive, "results.json")
    stages = result["stages"]
    for field, title in (
        ("packmol_seconds", "PACKMOL invocation (includes input setup)"),
        ("audit_seconds", "Periodic + rigid placement audits"),
    ):
        axes[1].plot(
            [s["atoms"] for s in stages],
            [s[field] for s in stages],
            "o-",
            label=title,
        )
    axes[1].axvline(100320, color="0.5", linestyle="--", label="Target: 100,320 atoms")
    axes[1].set(
        xlabel="Cumulative accepted atoms",
        ylabel="Time per accepted batch (s)",
        title=f"Fixed-prefix insertion: {result['status']}",
    )
    axes[1].legend(fontsize=7)
    for ax in axes:
        ax.grid(alpha=0.2)
    fig.suptitle("PE DP100, 165 chains; target density 0.15 g/cm³")
    fig.savefig(root / "packing-progress.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
