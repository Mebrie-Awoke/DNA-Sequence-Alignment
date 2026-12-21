"""Create a visual comparison of global and local DNA alignments.

Reads results/algorithm_comparison.csv and writes
results/alignment_comparison_visualization.png.
Requires matplotlib: python -m pip install matplotlib
"""

import csv
from pathlib import Path
from textwrap import fill

import matplotlib.pyplot as plt
import numpy as np


ROOT = Path(__file__).resolve().parent
INPUT_FILE = ROOT / "results" / "algorithm_comparison.csv"
OUTPUT_FILE = ROOT / "results" / "alignment_comparison_visualization.png"

REQUIRED_FIELDS = {
    "sequence_1",
    "sequence_2",
    "needleman_wunsch_identity_percent",
    "smith_waterman_identity_percent",
    "needleman_wunsch_alignment_length",
    "smith_waterman_alignment_length",
}


def load_comparison_data(file_path):
    """Load and validate pairwise comparison rows from the generated CSV."""
    with file_path.open("r", newline="", encoding="utf-8") as source:
        reader = csv.DictReader(source)
        missing = REQUIRED_FIELDS - set(reader.fieldnames or [])
        if missing:
            raise ValueError(
                "Comparison CSV is missing required columns: "
                + ", ".join(sorted(missing))
            )
        rows = list(reader)

    if not rows:
        raise ValueError("The comparison CSV contains no pairwise results.")

    return rows


def build_identity_matrix(rows, metric, sequence_names):
    """Build a symmetric identity matrix from pairwise comparison rows."""
    positions = {name: index for index, name in enumerate(sequence_names)}
    matrix = np.full((len(sequence_names), len(sequence_names)), np.nan)

    for index in range(len(sequence_names)):
        matrix[index, index] = 100.0

    for row in rows:
        first = positions[row["sequence_1"]]
        second = positions[row["sequence_2"]]
        value = float(row[metric])
        matrix[first, second] = value
        matrix[second, first] = value

    if np.isnan(matrix).any():
        raise ValueError("The CSV does not contain every unique sequence pair.")

    return matrix


def create_visualization():
    """Generate identity heatmaps and a global-versus-local scatter plot."""
    rows = load_comparison_data(INPUT_FILE)
    sequence_names = list(dict.fromkeys(
        name
        for row in rows
        for name in (row["sequence_1"], row["sequence_2"])
    ))

    expected_pairs = len(sequence_names) * (len(sequence_names) - 1) // 2
    if len(rows) != expected_pairs:
        raise ValueError(
            f"Expected {expected_pairs} unique pairwise rows, found {len(rows)}."
        )

    global_matrix = build_identity_matrix(
        rows, "needleman_wunsch_identity_percent", sequence_names
    )
    local_matrix = build_identity_matrix(
        rows, "smith_waterman_identity_percent", sequence_names
    )

    global_identity = np.array([
        float(row["needleman_wunsch_identity_percent"]) for row in rows
    ])
    local_identity = np.array([
        float(row["smith_waterman_identity_percent"]) for row in rows
    ])
    global_length = np.array([
        int(row["needleman_wunsch_alignment_length"]) for row in rows
    ])
    local_length = np.array([
        int(row["smith_waterman_alignment_length"]) for row in rows
    ])
    local_coverage = local_length / global_length

    labels = [fill(name.replace("_", " "), width=13) for name in sequence_names]

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9,
        "axes.titlesize": 11,
        "axes.labelsize": 9,
    })
    figure, axes = plt.subplots(
        1, 3, figsize=(19, 7), gridspec_kw={"width_ratios": [1, 1, 1.15]}
    )
    figure.suptitle(
        "Global vs. Local DNA Sequence Alignment",
        fontsize=17,
        fontweight="bold",
        y=0.98,
    )

    heatmap_settings = {
        "cmap": "YlGnBu",
        "vmin": 0,
        "vmax": 100,
    }
    heatmap_data = [
        (axes[0], global_matrix, "Needleman–Wunsch\nGlobal identity (%)"),
        (axes[1], local_matrix, "Smith–Waterman\nLocal identity (%)"),
    ]

    for axis, matrix, title in heatmap_data:
        image = axis.imshow(matrix, **heatmap_settings)
        axis.set_aspect("equal")
        axis.set_title(title, fontweight="bold", pad=12)
        axis.set_xticks(range(len(labels)), labels=labels, rotation=45, ha="right")
        axis.set_yticks(range(len(labels)), labels=labels)
        axis.tick_params(axis="both", labelsize=7)
        axis.set_xticks(np.arange(-0.5, len(labels), 1), minor=True)
        axis.set_yticks(np.arange(-0.5, len(labels), 1), minor=True)
        axis.grid(which="minor", color="white", linewidth=1.4)
        axis.tick_params(which="minor", bottom=False, left=False)

        for row_index in range(len(labels)):
            for column_index in range(len(labels)):
                value = matrix[row_index, column_index]
                text_color = "white" if value >= 65 else "black"
                axis.text(
                    column_index,
                    row_index,
                    f"{value:.0f}",
                    ha="center",
                    va="center",
                    fontsize=6.5,
                    color=text_color,
                )

    # Attach the shared 0–100% identity scale to the first heatmap only.
    # This keeps the colorbar clear of the second heatmap and its labels.
    colorbar = figure.colorbar(
        image, ax=axes[0], fraction=0.046, pad=0.04, shrink=0.82
    )
    colorbar.set_label("Sequence identity (%)", rotation=90, labelpad=10)

    scatter_axis = axes[2]
    scatter = scatter_axis.scatter(
        global_identity,
        local_identity,
        c=local_coverage,
        cmap="viridis",
        vmin=0,
        vmax=1,
        s=65,
        edgecolors="black",
        linewidths=0.45,
        alpha=0.9,
    )
    scatter_axis.plot(
        [0, 100], [0, 100], linestyle="--", color="gray", linewidth=1.2,
        label="Equal identity"
    )
    scatter_axis.set_xlim(30, 105)
    scatter_axis.set_ylim(30, 105)
    scatter_axis.set_xlabel("Needleman–Wunsch identity (%)")
    scatter_axis.set_ylabel("Smith–Waterman identity (%)")
    scatter_axis.set_title(
        "Identity across all 28 sequence pairs", fontweight="bold", pad=12
    )
    scatter_axis.grid(alpha=0.25)
    scatter_axis.legend(loc="lower right", fontsize=8)

    colorbar_scatter = figure.colorbar(scatter, ax=scatter_axis, fraction=0.046, pad=0.04)
    colorbar_scatter.set_label("Local / global alignment length")

    notable_pair = next(
        (
            row for row in rows
            if row["sequence_1"] == "Teff_Kuncho"
            and row["sequence_2"] == "Teff_new_species"
        ),
        None,
    )
    if notable_pair:
        x_value = float(notable_pair["needleman_wunsch_identity_percent"])
        y_value = float(notable_pair["smith_waterman_identity_percent"])
        scatter_axis.annotate(
            "Teff pair: 100%\nlocal identity over 52 bases",
            xy=(x_value, y_value),
            xytext=(x_value + 8, y_value - 17),
            fontsize=7.5,
            arrowprops={"arrowstyle": "->", "linewidth": 0.9},
            bbox={"boxstyle": "round,pad=0.3", "fc": "white", "alpha": 0.9},
        )

    figure.text(
        0.5,
        0.025,
        "Heatmaps show pairwise identity. The scatter compares identity percentages; "
        "point color shows local alignment length divided by global alignment length. "
        "A 100% local identity applies only to the selected region, not necessarily "
        "the complete DNA sequences.",
        ha="center",
        va="bottom",
        fontsize=8,
        wrap=True,
    )
    figure.tight_layout(rect=[0, 0.09, 1, 0.93])
    OUTPUT_FILE.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(OUTPUT_FILE, dpi=300, bbox_inches="tight")
    plt.close(figure)

    print(f"Visualization saved: {OUTPUT_FILE.relative_to(ROOT)}")
    print(f"Sequences visualized: {len(sequence_names)}")
    print(f"Pairwise comparisons visualized: {len(rows)}")


if __name__ == "__main__":
    create_visualization()
