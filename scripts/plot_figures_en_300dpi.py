#!/usr/bin/env python3
"""
plot_figures_en_300dpi.py
-------------------------
Standalone script to reproduce Figure 1 and Figure 2 (English labels, Okabe-Ito
colorblind-safe palette, 300 DPI PNG by default; optionally 600 DPI PDF/SVG/PNG)
directly from the repository's standardized `source_data/` tables.

Usage:
    python scripts/plot_figures_en_300dpi.py
    python scripts/plot_figures_en_300dpi.py --dpi 600 --formats png pdf svg
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

import matplotlib.gridspec as gridspec
import matplotlib.pyplot as plt
import numpy as np

# ------------------------------------------------------------------------------
# Style & Okabe-Ito Colorblind-Safe Palette (matches pipeline figure_style_config)
# ------------------------------------------------------------------------------
FIVE_SUPERPOPS = ["AFR", "AMR", "EAS", "EUR", "SAS"]
ACTIVE_MODELS = ["AlphaMissense", "ESM1b", "REVEL"]

TOOL_COLORS = {
    "AlphaMissense": "#0072B2",  # Blue
    "ESM1b": "#D55E00",          # Vermilion
    "REVEL": "#009E73",          # Bluish green
}

SUPERPOP_COLORS = {
    "AFR": "#E69F00",            # Orange
    "AMR": "#56B4E9",            # Sky blue
    "EAS": "#009E73",            # Bluish green (incl. 99 KHV)
    "EUR": "#0072B2",            # Blue (reference)
    "SAS": "#CC79A7",            # Reddish purple
}

AF_BIN_COLORS = ["#0072B2", "#56B4E9", "#009E73", "#E69F00", "#D55E00"]

# Fixed 5-stage filtering attrition values (verified in Step 1, Step 2, Step 4 metrics)
ATTRITION_STAGES = [
    ("1. Raw Variants\n(1000G 30x, 23 Chrs)", 128_534_756),
    ("2. Polymorphic CDS SNVs\n(2,504 Unrelated, PASS)", 1_181_873),
    ("3. Unique Missense\n(MANE Select Canonical)", 630_351),
    ("4. Complete-Case Set\n(AM + ESM1b + REVEL)", 594_437),
    ("5. Common Benign BA1\n(AF > 5%, 5-Pop Union)", 33_363),
]


def configure_matplotlib() -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
        "font.size": 10,
        "axes.titlesize": 11.2,
        "axes.titleweight": "bold",
        "axes.labelsize": 10.2,
        "axes.labelweight": "bold",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.labelsize": 9.3,
        "ytick.labelsize": 9.3,
        "legend.fontsize": 8.6,
        "legend.frameon": True,
        "legend.framealpha": 0.94,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
    })


def read_csv_dicts(path: Path) -> list[dict[str, str]]:
    with open(path, "r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def plot_figure1(source_dir: Path, out_dir: Path, dpi: int, formats: list[str]) -> list[Path]:
    """Generate Figure 1: Filtering workflow, 5-band AF distribution, and BA1 size/ClinVar-unseen."""
    t2_rows = read_csv_dicts(source_dir / "Table2_Variant_Distribution_BA1.csv")
    af5_rows = read_csv_dicts(source_dir / "AF_5Bands_Distribution_5Ancestries.csv")

    t2_by_pop = {r["Superpopulation_Group"]: r for r in t2_rows}
    af5_by_pop = {r["Superpopulation_Group"]: r for r in af5_rows}

    fig = plt.figure(figsize=(14.5, 9.2), dpi=150)
    gs = gridspec.GridSpec(
        2, 2,
        height_ratios=[1.0, 1.12],
        width_ratios=[1.12, 1.0],
        hspace=0.38,
        wspace=0.28,
    )

    # --- Panel A: 5-Stage Filtering Attrition ---
    ax_a = fig.add_subplot(gs[0, :])
    stage_labels = [s[0] for s in ATTRITION_STAGES]
    stage_vals = [s[1] for s in ATTRITION_STAGES]
    bar_colors_a = ["#4D4D4D", "#56B4E9", "#0072B2", "#009E73", "#E69F00"]

    x_a = np.arange(len(stage_labels))
    bars_a = ax_a.bar(
        x_a, stage_vals, color=bar_colors_a, width=0.52, edgecolor="black", linewidth=0.6
    )
    ax_a.set_yscale("log")
    ax_a.set_ylim(min(stage_vals) * 0.28, max(stage_vals) * 6.5)
    ax_a.set_xticks(x_a)
    ax_a.set_xticklabels(stage_labels, fontsize=9.2)
    ax_a.set_ylabel("Number of Variants (log10 scale)")
    ax_a.set_title(
        "A. Five-Stage Variant Filtering Pipeline (1000 Genomes 30x GRCh38 to BA1 Benchmark)",
        loc="left",
        pad=10,
    )
    ax_a.grid(axis="y", linestyle="--", alpha=0.35)

    for bar, val in zip(bars_a, stage_vals):
        ax_a.text(
            bar.get_x() + bar.get_width() / 2.0,
            val * 1.24,
            f"{val:,}",
            ha="center",
            va="bottom",
            fontsize=9.5,
            fontweight="bold",
            color="#1A1A1A",
        )

    # --- Panel B: 5-Band Allele Frequency Distribution ---
    ax_b = fig.add_subplot(gs[1, 0])
    x_b = np.arange(len(FIVE_SUPERPOPS))
    bottom_b = np.zeros(len(FIVE_SUPERPOPS))

    af_specs = [
        ("VeryRare_lt0.1pct_Pct", "< 0.1% (Very rare)"),
        ("Rare_0.1_to_1pct_Pct", "0.1% – < 1% (Rare)"),
        ("LowFreq_1_to_5pct_Pct", "1% – 5% (Low-frequency)"),
        ("Common_5_to_20pct_Pct", "> 5% – < 20% (Common)"),
        ("VeryCommon_ge20pct_Pct", "≥ 20% (Very common)"),
    ]

    for (col_p, lbl_p), col_hex in zip(af_specs, AF_BIN_COLORS):
        vals = np.array([float(af5_by_pop[p][col_p]) for p in FIVE_SUPERPOPS], dtype=float)
        ax_b.bar(
            x_b,
            vals,
            bottom=bottom_b,
            color=col_hex,
            width=0.58,
            edgecolor="white",
            linewidth=0.5,
            label=lbl_p,
        )
        bottom_b += vals

    ax_b.set_xticks(x_b)
    ax_b.set_xticklabels(
        [
            f"{p}\n(n={int(float(af5_by_pop[p]['Total_Polymorphic_N'])):,})"
            for p in FIVE_SUPERPOPS
        ],
        fontsize=9.1,
    )
    ax_b.set_ylim(0, 132)
    ax_b.set_yticks([0, 20, 40, 60, 80, 100])
    ax_b.set_ylabel("Proportion of Missense Variants (%)")
    ax_b.set_title(
        "B. Allele Frequency Spectrum Across Five Ancestry Superpopulations",
        loc="left",
        pad=8,
    )
    ax_b.legend(
        loc="upper center",
        ncol=2,
        fontsize=8.1,
        frameon=True,
        borderpad=0.35,
        labelspacing=0.32,
        columnspacing=1.2,
    )
    ax_b.grid(axis="y", linestyle="--", alpha=0.3)

    # --- Panel C: BA1 Size & ClinVar-Unseen Proportion ---
    ax_c = fig.add_subplot(gs[1, 1])
    x_c = np.arange(len(FIVE_SUPERPOPS))
    ba1_n = np.array(
        [int(float(t2_by_pop[p]["BA1_Total_AF_gt_5pct_N"])) for p in FIVE_SUPERPOPS],
        dtype=int,
    )
    unseen_pct = np.array(
        [float(t2_by_pop[p]["BA1_ClinVar_Unseen_Pct"]) for p in FIVE_SUPERPOPS],
        dtype=float,
    )
    pop_cols_c = [SUPERPOP_COLORS[p] for p in FIVE_SUPERPOPS]

    bars_c = ax_c.bar(
        x_c,
        ba1_n,
        color=pop_cols_c,
        width=0.52,
        alpha=0.90,
        edgecolor="black",
        linewidth=0.6,
        label="BA1 variants (AF > 5%)",
    )
    ax_c.set_xticks(x_c)
    ax_c.set_xticklabels(FIVE_SUPERPOPS, fontsize=9.8, fontweight="bold")
    ax_c.set_ylabel("Number of BA1 Variants (AF > 5%)", color="#1A1A1A")
    ax_c.set_ylim(0, max(ba1_n) * 1.32)
    ax_c.grid(axis="y", linestyle="--", alpha=0.3)

    for bar, val in zip(bars_c, ba1_n):
        ax_c.text(
            bar.get_x() + bar.get_width() / 2.0,
            val + max(ba1_n) * 0.02,
            f"{val:,}",
            ha="center",
            va="bottom",
            fontsize=8.8,
        )

    ax_c2 = ax_c.twinx()
    ax_c2.spines["top"].set_visible(False)
    ax_c2.plot(
        x_c,
        unseen_pct,
        color="#1A1A1A",
        marker="o",
        linewidth=2.1,
        markersize=6.6,
        label="Absent from ClinVar (%)",
    )
    ax_c2.set_ylabel("Proportion Absent from ClinVar (%)", color="#1A1A1A")
    ax_c2.set_ylim(0, max(unseen_pct.max() * 1.42, 30))

    for xi, pct in zip(x_c, unseen_pct):
        ax_c2.annotate(
            f"{pct:.1f}%",
            (xi, pct),
            textcoords="offset points",
            xytext=(0, 8),
            ha="center",
            fontsize=8.7,
            fontweight="bold",
        )

    h1, l1 = ax_c.get_legend_handles_labels()
    h2, l2 = ax_c2.get_legend_handles_labels()
    ax_c.legend(h1 + h2, l1 + l2, loc="upper right", fontsize=8.2)
    ax_c.set_title("C. BA1 Benchmark Size & ClinVar Independence", loc="left", pad=8)

    fig.suptitle(
        "Figure 1. Missense Variant Filtering Pipeline and BA1 Benchmark Distribution Across Five Superpopulations (1000 Genomes 30x, GRCh38)",
        fontsize=12.2,
        fontweight="bold",
        y=0.985,
    )

    saved = []
    for ext in formats:
        out_path = out_dir / f"Figure1_English_{dpi}dpi.{ext}"
        fig.savefig(out_path, dpi=dpi, bbox_inches="tight", facecolor="white")
        saved.append(out_path)
    plt.close(fig)
    return saved


def plot_figure2(source_dir: Path, out_dir: Path, dpi: int, formats: list[str]) -> list[Path]:
    """Generate Figure 2: BA1 UpSet false-positive combinations, Spearman/Cohen matrix, and Fleiss' kappa."""
    t4_rows = read_csv_dicts(source_dir / "Table4_Concordance_Spearman_Cohen_Fleiss.csv")
    t5_rows = read_csv_dicts(source_dir / "Table5_UpSet_6_Discordant_Patterns.csv")

    # 1. Extract 7 UpSet combinations (sorted descending by BA1 count)
    upset_rows = [
        r for r in t5_rows
        if r["Pattern_Category"] in ("Discordant_Conflict", "Unanimous_All3_Pathogenic_FP")
    ]
    upset_rows.sort(key=lambda r: int(float(r["BA1_Any5Superpop_N"])), reverse=True)

    # 2. Extract pairwise Spearman rho (upper) & Cohen's kappa (lower) for ALL Complete-Case
    pair_all = [
        r for r in t4_rows
        if r["Metric_Type"] == "Pairwise_Spearman_Cohens_Kappa"
        and r["Scope"] == "1_All_Polymorphic_CompleteCase"
        and r["Superpopulation_Group"] == "ALL"
    ]

    n_m = len(ACTIVE_MODELS)
    mat_comb = np.ones((n_m, n_m), dtype=float)
    annot_mat = np.full((n_m, n_m), "1.00", dtype=object)

    for i, t1 in enumerate(ACTIVE_MODELS):
        for j, t2 in enumerate(ACTIVE_MODELS):
            if i == j:
                continue
            matches = [
                r for r in pair_all
                if r["Models_or_Pair"] in (f"{t1} vs {t2}", f"{t2} vs {t1}")
            ]
            if not matches:
                continue
            rec = matches[0]
            if i < j:
                val = float(rec["Spearman_Rho_Aligned"])
                mat_comb[i, j] = val
                annot_mat[i, j] = f"ρ = {val:.3f}"
            else:
                val = float(rec["Cohens_Kappa"])
                mat_comb[i, j] = val
                annot_mat[i, j] = f"κ = {val:.3f}"

    # 3. Extract Fleiss' kappa across 5 superpopulations (All Polymorphic vs Common BA1)
    fl_all_map = {
        r["Superpopulation_Group"]: float(r["Fleiss_Kappa"])
        for r in t4_rows
        if r["Metric_Type"] == "MultiModel_Fleiss_Kappa"
        and r["Scope"] == "1_All_Polymorphic_CompleteCase"
        and r["Superpopulation_Group"] in FIVE_SUPERPOPS
    }
    fl_ba1_map = {
        r["Superpopulation_Group"]: float(r["Fleiss_Kappa"])
        for r in t4_rows
        if r["Metric_Type"] == "MultiModel_Fleiss_Kappa"
        and r["Scope"] == "2_Common_BA1_CompleteCase (AF>5%)"
        and r["Superpopulation_Group"] in FIVE_SUPERPOPS
    }

    # --- Layout ---
    fig = plt.figure(figsize=(15.0, 9.0), dpi=150)
    outer_gs = gridspec.GridSpec(1, 2, width_ratios=[1.14, 1.0], wspace=0.26)

    # --- Panel A: UpSet Plot ---
    left_gs = gridspec.GridSpecFromSubplotSpec(
        2, 1, subplot_spec=outer_gs[0], height_ratios=[2.35, 1.0], hspace=0.06
    )
    ax_up_bar = fig.add_subplot(left_gs[0])
    ax_up_mat = fig.add_subplot(left_gs[1])

    x_u = np.arange(len(upset_rows))
    counts_u = np.array([int(float(r["BA1_Any5Superpop_N"])) for r in upset_rows], dtype=int)
    votes_u = np.array([int(float(r["N_Models_Pred_Patho"])) for r in upset_rows], dtype=int)
    u_colors = ["#D55E00" if nv == n_m else "#0072B2" for nv in votes_u]

    bars_u = ax_up_bar.bar(
        x_u, counts_u, color=u_colors, width=0.56, edgecolor="black", linewidth=0.6
    )
    ax_up_bar.set_ylim(0, max(counts_u) * 1.22)
    ax_up_bar.set_xlim(-0.6, len(upset_rows) - 0.4)
    ax_up_bar.set_xticks(x_u)
    ax_up_bar.set_xticklabels([])
    ax_up_bar.set_ylabel("BA1 Variants Predicted Pathogenic (n)")
    ax_up_bar.set_title(
        "A. False-Positive Intersections & Conflict Patterns on BA1 (UpSet)",
        loc="left",
        pad=10,
    )
    ax_up_bar.grid(axis="y", linestyle="--", alpha=0.35)

    # Legend for discordant vs unanimous FP bars
    from matplotlib.patches import Patch
    ax_up_bar.legend(
        handles=[
            Patch(facecolor="#0072B2", edgecolor="black", linewidth=0.6, label="Discordant (1–2 models FP; n = 4,325)"),
            Patch(facecolor="#D55E00", edgecolor="black", linewidth=0.6, label="Unanimous all 3 models FP (n = 176)"),
        ],
        loc="upper right",
        fontsize=8.3,
    )

    for b, cnt in zip(bars_u, counts_u):
        ax_up_bar.text(
            b.get_x() + b.get_width() / 2.0,
            cnt + max(counts_u) * 0.02,
            f"{cnt:,}",
            ha="center",
            va="bottom",
            fontsize=9.0,
            fontweight="bold",
        )

    pred_cols = ["Pred_AlphaMissense", "Pred_ESM1b", "Pred_REVEL"]
    for row_i, (tname, pcol) in enumerate(zip(ACTIVE_MODELS, pred_cols)):
        ax_up_mat.axhline(row_i, color="#EEEEEE", linewidth=10, zorder=0)
        for col_j in x_u:
            active = int(float(upset_rows[col_j][pcol])) == 1
            ax_up_mat.scatter(
                col_j,
                row_i,
                s=105 if active else 55,
                color=TOOL_COLORS[tname] if active else "#D9D9D9",
                edgecolors="#222222" if active else "#BDBDBD",
                linewidth=0.8,
                zorder=3,
            )

    for col_j in x_u:
        active_ys = [
            row_i
            for row_i, pcol in enumerate(pred_cols)
            if int(float(upset_rows[col_j][pcol])) == 1
        ]
        if len(active_ys) >= 2:
            ax_up_mat.plot(
                [col_j, col_j],
                [min(active_ys), max(active_ys)],
                color="#222222",
                linewidth=2.2,
                zorder=2,
            )

    ax_up_mat.set_xlim(-0.6, len(upset_rows) - 0.4)
    ax_up_mat.set_yticks(range(n_m))
    ax_up_mat.set_yticklabels(ACTIVE_MODELS, fontsize=9.8, fontweight="bold")
    ax_up_mat.set_ylim(-0.6, n_m - 0.4)
    ax_up_mat.invert_yaxis()
    ax_up_mat.set_xticks(x_u)
    ax_up_mat.set_xticklabels(
        [r["UpSet_Combination_Label"] for r in upset_rows],
        fontsize=8.9,
        rotation=20,
        ha="right",
    )
    ax_up_mat.spines["left"].set_visible(False)
    ax_up_mat.spines["bottom"].set_visible(False)
    ax_up_mat.tick_params(axis="y", length=0)

    # --- Panel B & C (Right Column) ---
    right_gs = gridspec.GridSpecFromSubplotSpec(
        2, 1, subplot_spec=outer_gs[1], height_ratios=[1.1, 1.0], hspace=0.40
    )

    ax_hm = fig.add_subplot(right_gs[0])
    im = ax_hm.imshow(mat_comb, cmap="YlGnBu", vmin=0.0, vmax=1.0, aspect="auto")
    ax_hm.set_xticks(range(n_m))
    ax_hm.set_yticks(range(n_m))
    ax_hm.set_xticklabels(ACTIVE_MODELS, fontsize=9.8, fontweight="bold")
    ax_hm.set_yticklabels(ACTIVE_MODELS, fontsize=9.8, fontweight="bold")
    ax_hm.set_title(
        "B. Pairwise Spearman ρ (Upper) & Cohen's κ (Lower; ALL, n = 594,437)",
        loc="left",
        pad=8,
    )

    for i in range(n_m):
        for j in range(n_m):
            txt_col = "white" if mat_comb[i, j] >= 0.65 else "#111111"
            ax_hm.text(
                j,
                i,
                annot_mat[i, j],
                ha="center",
                va="center",
                color=txt_col,
                fontsize=9.8,
                fontweight="bold",
            )

    cbar = fig.colorbar(im, ax=ax_hm, fraction=0.046, pad=0.04)
    cbar.set_label("Agreement Coefficient (0 – 1)", fontsize=9)

    ax_fl = fig.add_subplot(right_gs[1])
    x_f = np.arange(len(FIVE_SUPERPOPS))
    w = 0.35
    vals_all = [fl_all_map[p] for p in FIVE_SUPERPOPS]
    vals_ba1 = [fl_ba1_map[p] for p in FIVE_SUPERPOPS]

    b1 = ax_fl.bar(
        x_f - w / 2,
        vals_all,
        width=w,
        color="#0072B2",
        edgecolor="black",
        linewidth=0.6,
        label="All polymorphic missense",
    )
    b2 = ax_fl.bar(
        x_f + w / 2,
        vals_ba1,
        width=w,
        color="#E69F00",
        edgecolor="black",
        linewidth=0.6,
        label="Common benign BA1 (AF > 5%)",
    )

    ax_fl.set_xticks(x_f)
    ax_fl.set_xticklabels(FIVE_SUPERPOPS, fontsize=9.8, fontweight="bold")
    ax_fl.set_ylim(0, 1.05)
    ax_fl.set_ylabel("Multi-Model Fleiss' Kappa (κ)")
    ax_fl.set_title(
        "C. Multi-Model Concordance (Fleiss' κ) Across Five Superpopulations",
        loc="left",
        pad=8,
    )
    ax_fl.grid(axis="y", linestyle="--", alpha=0.35)
    ax_fl.legend(loc="upper right", fontsize=8.5)

    for bars in (b1, b2):
        for bar in bars:
            h = bar.get_height()
            if np.isfinite(h):
                ax_fl.text(
                    bar.get_x() + bar.get_width() / 2.0,
                    h + 0.02,
                    f"{h:.2f}",
                    ha="center",
                    va="bottom",
                    fontsize=8.6,
                )

    fig.suptitle(
        "Figure 2. Inter-Model Concordance and False-Positive Conflict Patterns Among AlphaMissense, ESM1b, and REVEL",
        fontsize=12.4,
        fontweight="bold",
        y=0.985,
    )

    saved = []
    for ext in formats:
        out_path = out_dir / f"Figure2_English_{dpi}dpi.{ext}"
        fig.savefig(out_path, dpi=dpi, bbox_inches="tight", facecolor="white")
        saved.append(out_path)
    plt.close(fig)
    return saved


def main() -> None:
    repo_root = Path(__file__).resolve().parent.parent
    parser = argparse.ArgumentParser(
        description="Reproduce English publication figures (Figure 1 & Figure 2) from source_data/."
    )
    parser.add_argument(
        "--source-dir",
        type=Path,
        default=repo_root / "source_data",
        help="Path to source_data/ directory (default: <repo>/source_data).",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=repo_root / "figures",
        help="Output directory for rendered figures (default: <repo>/figures).",
    )
    parser.add_argument(
        "--dpi",
        type=int,
        default=300,
        help="Export resolution in DPI (default: 300; use 600 for journal print submission).",
    )
    parser.add_argument(
        "--formats",
        nargs="+",
        default=["png"],
        choices=["png", "pdf", "svg"],
        help="Output image formats (default: png).",
    )
    args = parser.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    configure_matplotlib()

    f1_paths = plot_figure1(args.source_dir, args.out_dir, args.dpi, args.formats)
    f2_paths = plot_figure2(args.source_dir, args.out_dir, args.dpi, args.formats)

    for p in f1_paths + f2_paths:
        print(f"[OK] Saved {p} ({p.stat().st_size / 1024:.1f} KB)")


if __name__ == "__main__":
    main()
