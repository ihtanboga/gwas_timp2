"""v0.3 — manuscript figures (4 main + 4 supp PNG + PDF, 300 dpi)."""
from __future__ import annotations

import math
from pathlib import Path

import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
import polars as pl
import seaborn as sns

ROOT = Path("/Users/apple/Desktop/gwas")
FIG_DIR = ROOT / "results/manuscript/figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

GENE_FDR = ROOT / "results/mr/phase2/cad_aragam2022_ukbppp_fdr_gene.tsv"
TIER = ROOT / "results/prioritization/tier_table_DRAFT_v0.3.tsv"
ABF = ROOT / "results/coloc/cad_coloc_summary.tsv"
SUSIE = ROOT / "results/coloc/susie/cad_coloc_susie_summary_fixed_v0.3.tsv"
DECODE_GENE = ROOT / "results/replication/decode/decode_replication_gene_level.tsv"
FINNGEN = ROOT / "results/replication/finngen_replication.tsv"
EQTLGEN = ROOT / "results/replication/eqtlgen_support.tsv"

sns.set_theme(style="ticks", font_scale=1.0)
plt.rcParams.update({
    "savefig.dpi": 300,
    "figure.dpi": 100,
    "font.family": "DejaVu Sans",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})


def save(fig, name: str):
    fig.savefig(FIG_DIR / f"{name}.png", bbox_inches="tight")
    fig.savefig(FIG_DIR / f"{name}.pdf", bbox_inches="tight")
    plt.close(fig)
    print(f"  saved: {name}.png + .pdf")


# ────────────────────────────────────────────────────────────────────────────
# FIGURE 1 — Pipeline / tier framework schematic
# ────────────────────────────────────────────────────────────────────────────
def figure1_pipeline():
    fig, ax = plt.subplots(figsize=(11, 8))
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 10)
    ax.axis("off")

    # Color palette
    c_data = "#3B82F6"
    c_filter = "#10B981"
    c_evidence = "#F59E0B"
    c_tier1A = "#9CA3AF"
    c_tier1B = "#EF4444"
    c_tier2 = "#FBBF24"
    c_tier3 = "#D1D5DB"

    def box(x, y, w, h, text, color, fontsize=9, weight="normal"):
        rect = mpatches.FancyBboxPatch(
            (x, y), w, h, boxstyle="round,pad=0.05",
            linewidth=1.2, edgecolor="black", facecolor=color, alpha=0.85,
        )
        ax.add_patch(rect)
        ax.text(x + w/2, y + h/2, text, ha="center", va="center",
                fontsize=fontsize, weight=weight, wrap=True)

    def arrow(x1, y1, x2, y2):
        ax.annotate("", xy=(x2, y2), xytext=(x1, y1),
                     arrowprops=dict(arrowstyle="->", lw=1.5, color="black"))

    # Inputs
    box(0.3, 8.5, 2.4, 1.0, "UKB-PPP\ncis-pQTL\n(2,866 analytes)", c_data, weight="bold")
    box(7.3, 8.5, 2.4, 1.0, "Aragam 2022\nCAD GWAS\n(181K cases)", c_data, weight="bold")

    # MR
    box(3.5, 7.0, 3.0, 0.8, "MR (Wald) per gene\nq-value (BH-FDR)", c_filter)
    arrow(1.5, 8.5, 4.5, 7.8)
    arrow(8.5, 8.5, 5.5, 7.8)

    # Coloc
    box(0.3, 5.5, 2.4, 0.9, "coloc.abf\np12 sensitivity\n{1e-6..1e-4}", c_filter)
    box(3.5, 5.5, 3.0, 0.9, "coloc.susie\n1000G EUR LD\nLD-QC diagnostic", c_filter)
    box(7.3, 5.5, 2.4, 0.9, "pQTL-pQTL coloc\n(multi-protein\nclusters)", c_filter)
    arrow(5.0, 7.0, 5.0, 6.4)
    arrow(5.0, 7.0, 1.5, 6.4)
    arrow(5.0, 7.0, 8.5, 6.4)

    # Replication
    box(0.3, 4.0, 2.4, 0.9, "FinnGen R12\nI9_CHD\n(56K cases)", c_evidence)
    box(3.5, 4.0, 3.0, 0.9, "deCODE SomaScan\nFerkingstad 2021", c_evidence)
    box(7.3, 4.0, 2.4, 0.9, "eQTLGen\nwhole-blood\ncis-eQTL", c_evidence)
    arrow(1.5, 5.5, 1.5, 4.9)
    arrow(5.0, 5.5, 5.0, 4.9)
    arrow(8.5, 5.5, 8.5, 4.9)

    # Tier output
    box(0.3, 2.0, 2.0, 1.4,
        "Tier 1A\nCalibration anchors (5)\n+ canonical (5)",
        c_tier1A, fontsize=8)
    box(2.5, 2.0, 2.0, 1.4,
        "Tier 1B\nUnderexplored\ncandidates (8)\nTIMP2 ⭐",
        c_tier1B, weight="bold", fontsize=8)
    box(4.7, 2.0, 2.0, 1.4,
        "Tier 2\nBorderline /\nunresolved\nlocus (5)",
        c_tier2, fontsize=8)
    box(6.9, 2.0, 2.8, 1.4,
        "Tier 3\nMR-only\n(83) +\nq≥0.05 OK (1751)",
        c_tier3, fontsize=8)

    arrow(1.5, 4.0, 1.3, 3.4)
    arrow(5.0, 4.0, 3.5, 3.4)
    arrow(5.0, 4.0, 5.7, 3.4)
    arrow(8.5, 4.0, 8.3, 3.4)

    # Title
    ax.text(5, 9.8, "Multi-tier evidence framework for cardiovascular protein drug-target adjudication",
            ha="center", va="center", fontsize=12, weight="bold")
    # Footer caption
    ax.text(5, 0.5,
            "1,858 UniProt-collapsed testable gene-level protein targets → "
            "107 q<0.05 → tier-stratified output",
            ha="center", va="center", fontsize=10, style="italic")

    save(fig, "Figure_1_pipeline_tier_framework")


# ────────────────────────────────────────────────────────────────────────────
# FIGURE 2 — Volcano of MR with tier colors
# ────────────────────────────────────────────────────────────────────────────
def figure2_volcano():
    df = pl.read_csv(TIER, separator="\t").filter(
        pl.col("status") == "OK"
    ).select([
        "gene", "OR", "wald_p", "q_bh_gene", "tier"
    ])

    df = df.with_columns([
        pl.col("OR").log().alias("log_or"),
        (-pl.col("q_bh_gene").log10()).alias("neg_log10_q"),
    ])

    # Color by tier (collapsed)
    tier_color = {
        "Tier_1A_calibration_anchor":          "#7C3AED",  # purple
        "Tier_1A_canonical_non_novel":         "#9CA3AF",  # gray
        "Tier_1B_candidate_underexplored":     "#EF4444",  # red
        "Tier_2_borderline_conflicted":        "#F59E0B",  # orange
        "Tier_2_secondary_endpoint_supportive":"#FBBF24",  # yellow
        "Tier_2_no_finngen_replication":       "#FCD34D",  # light yellow
        "Tier_2_unresolved_locus_complement":  "#FCA5A5",  # light red
        "Tier_3_strong_MR_no_coloc_15q26_cluster": "#FDA4AF",
        "Tier_3_MR_only_q_lt_0.05":            "#D1D5DB",
        "Tier_3_suggestive_q_ge_0.05":         "#E5E7EB",
    }

    fig, ax = plt.subplots(figsize=(11, 7))

    # Plot Tier 3 first (background)
    bg_tiers = ["Tier_3_suggestive_q_ge_0.05", "Tier_3_MR_only_q_lt_0.05"]
    for t in bg_tiers:
        sub = df.filter(pl.col("tier") == t)
        if len(sub) > 0:
            ax.scatter(sub["log_or"], sub["neg_log10_q"],
                       s=8, c=tier_color[t], alpha=0.4, edgecolor="none",
                       label=t.replace("Tier_3_", "T3 ").replace("_", " ")[:30])

    # Plot Tier 2 + Tier 1
    fg_tiers = [t for t in tier_color if t not in bg_tiers]
    for t in fg_tiers:
        sub = df.filter(pl.col("tier") == t)
        if len(sub) > 0:
            ax.scatter(sub["log_or"], sub["neg_log10_q"],
                       s=60, c=tier_color[t], alpha=0.9,
                       edgecolor="black", linewidth=0.5,
                       label=t.replace("Tier_", "T").replace("_", " ")[:38])

    # Annotate Tier 1A + Tier 1B + selected
    annot_genes = (
        ["PCSK9", "LPA", "IL6R", "F2R", "ASGR1"] +
        ["APOE", "ANGPTL4", "CELSR2", "FGF5", "GALNT2"] +
        ["FES", "TGFB1", "FN1", "HYOU1", "TIMP2", "LMOD1", "COL6A3", "INHBC"] +
        ["PECAM1", "PDLIM7", "PDZK1", "C1S", "C1R", "FURIN"]
    )
    for r in df.filter(pl.col("gene").is_in(annot_genes)).iter_rows(named=True):
        weight = "bold" if r["tier"] == "Tier_1B_candidate_underexplored" else "normal"
        ax.annotate(r["gene"], (r["log_or"], r["neg_log10_q"]),
                     fontsize=8.5, weight=weight,
                     xytext=(4, 4), textcoords="offset points")

    # q=0.05 line
    ax.axhline(-math.log10(0.05), color="black", lw=0.8, linestyle="--", alpha=0.5)
    ax.text(ax.get_xlim()[1] * 0.9, -math.log10(0.05) + 0.5, "q = 0.05",
            fontsize=9, ha="right", style="italic")
    ax.axvline(0, color="black", lw=0.8, alpha=0.3)

    ax.set_xlabel("log(OR per 1 SD higher genetically-predicted protein)", fontsize=11)
    ax.set_ylabel(r"$-\log_{10}$ (gene-level BH q-value)", fontsize=11)
    ax.set_title("Figure 2. Proteome-wide cis-pQTL → CAD MR (UKB-PPP × Aragam 2022)\n"
                  "1,858 UniProt-collapsed testable gene-level protein targets",
                  fontsize=11)
    ax.legend(loc="upper left", fontsize=7, ncol=2, framealpha=0.85)

    save(fig, "Figure_2_volcano_tier_colored")


# ────────────────────────────────────────────────────────────────────────────
# FIGURE 3 — Tier 1B evidence matrix (forest + heat tile)
# ────────────────────────────────────────────────────────────────────────────
def figure3_tier1b_evidence():
    df = pl.read_csv(TIER, separator="\t")
    candidates = df.filter(
        pl.col("tier").is_in([
            "Tier_1B_candidate_underexplored",
            "Tier_2_borderline_conflicted",  # PECAM1
        ])
    ).select([
        "gene", "OR", "OR_lci", "OR_uci", "q_bh_gene", "F_stat",
        "abf_pph4", "PPH4_p12_1e-06",
        "susie_decision", "decode_gene_status", "fg_chd_p", "tier"
    ]).sort("q_bh_gene")
    n = len(candidates)
    genes = candidates["gene"].to_list()

    fig = plt.figure(figsize=(13, 0.55*n + 2))
    gs = fig.add_gridspec(1, 2, width_ratios=[2.2, 2], wspace=0.05)

    # LEFT: forest
    ax1 = fig.add_subplot(gs[0])
    ys = np.arange(n)
    or_vals = candidates["OR"].to_list()
    lci = candidates["OR_lci"].to_list()
    uci = candidates["OR_uci"].to_list()
    for i, (o, l, u, g) in enumerate(zip(or_vals, lci, uci, genes)):
        c = "#EF4444" if g != "PECAM1" else "#F59E0B"
        ax1.plot([l, u], [i, i], color=c, lw=2)
        ax1.scatter([o], [i], s=70, color=c, edgecolor="black", zorder=3,
                     marker="s" if g == "TIMP2" else "o")
    ax1.axvline(1.0, color="black", lw=1, linestyle="--", alpha=0.5)
    ax1.set_yticks(ys)
    label_with_marker = []
    for g in genes:
        if g == "TIMP2":
            label_with_marker.append(f"{g} ⭐")
        elif g == "FES":
            label_with_marker.append(f"{g}* (15q26 cluster)")
        elif g == "PECAM1":
            label_with_marker.append(f"{g} (T2 borderline)")
        else:
            label_with_marker.append(g)
    ax1.set_yticklabels(label_with_marker, fontsize=10)
    ax1.invert_yaxis()
    ax1.set_xlabel("OR per 1 SD higher protein (95% CI)", fontsize=10)
    ax1.set_title("Tier 1B candidate targets — MR effect", fontsize=11, weight="bold")
    ax1.grid(axis="x", alpha=0.3)
    ax1.set_xscale("log")

    # RIGHT: evidence tile matrix
    ax2 = fig.add_subplot(gs[1])
    ax2.set_yticks(ys); ax2.set_yticklabels([]); ax2.invert_yaxis()
    cols_label = ["abf\nPP.H4≥0.80", "abf\np12=1e-6\nstable", "SuSiE", "FinnGen\nCHD", "deCODE\ngene-level"]
    ncol = len(cols_label)
    for i, r in enumerate(candidates.iter_rows(named=True)):
        # abf
        col = "#10B981" if (r.get("abf_pph4") or 0) >= 0.80 else "#F87171"
        # abf p12=1e-6 stable
        try:
            stable = (r.get("PPH4_p12_1e-06") or 0) >= 0.80
        except (TypeError, ValueError):
            stable = False
        col_stable = "#10B981" if stable else "#F87171"
        # SuSiE
        susie = (r.get("susie_decision") or "")
        if "very_strong" in susie or "strong_susie" in susie:
            col_susie = "#10B981"
        elif "FAIL" in susie:
            col_susie = "#94A3B8"  # supportive only
        else:
            col_susie = "#F87171"
        # FinnGen
        try:
            fg_p = float(r.get("fg_chd_p") or 1)
        except (TypeError, ValueError):
            fg_p = 1
        col_fg = "#10B981" if fg_p < 0.05 else "#F87171"
        # deCODE
        ds = r.get("decode_gene_status") or ""
        if ds == "PASS":
            col_de = "#10B981"
        elif ds == "OK_no_pass":
            col_de = "#FBBF24"
        elif ds == "NOT_ON_PANEL":
            col_de = "#94A3B8"
        elif "complex" in ds.lower() or "mismatch" in ds.lower():
            col_de = "#94A3B8"
        else:
            col_de = "#F87171"

        for j, c in enumerate([col, col_stable, col_susie, col_fg, col_de]):
            ax2.add_patch(mpatches.Rectangle((j, i - 0.4), 0.95, 0.8,
                                              facecolor=c, edgecolor="black", lw=0.5))
        # Numerical labels
        try:
            ax2.text(0.475, i, f"{float(r.get('abf_pph4') or 0):.2f}", ha="center", va="center",
                     fontsize=8, color="white" if col == "#10B981" else "black")
        except (TypeError, ValueError):
            pass
        ax2.text(2.475, i, susie.replace("_susie","").replace("_",""),
                  ha="center", va="center", fontsize=7, color="white" if col_susie == "#10B981" else "black")
        try:
            ax2.text(3.475, i, f"{fg_p:.0e}" if fg_p < 1 else "—", ha="center", va="center", fontsize=7,
                      color="white" if col_fg == "#10B981" else "black")
        except (TypeError, ValueError):
            pass
        ax2.text(4.475, i, ds.replace("_"," ") if ds else "—",
                  ha="center", va="center", fontsize=7,
                  color="white" if col_de == "#10B981" else "black")

    ax2.set_xticks(np.arange(ncol) + 0.475)
    ax2.set_xticklabels(cols_label, fontsize=9)
    ax2.set_xlim(-0.1, ncol + 0.1)
    ax2.set_ylim(n - 0.5, -0.5)
    ax2.set_title("Multi-layer evidence", fontsize=11, weight="bold")
    ax2.set_xticks(np.arange(ncol) + 0.475)
    ax2.set_yticks(ys); ax2.set_yticklabels([])
    ax2.spines["top"].set_visible(False); ax2.spines["right"].set_visible(False)
    ax2.spines["bottom"].set_visible(False); ax2.spines["left"].set_visible(False)

    # Legend (small)
    leg = [
        mpatches.Patch(color="#10B981", label="PASS / supportive"),
        mpatches.Patch(color="#FBBF24", label="OK no pass"),
        mpatches.Patch(color="#94A3B8", label="not testable / supportive only"),
        mpatches.Patch(color="#F87171", label="fail / no support"),
    ]
    ax2.legend(handles=leg, loc="lower center", bbox_to_anchor=(0.5, -0.18),
                ncol=4, fontsize=8, frameon=False)

    fig.suptitle("Figure 3. Tier 1B candidate targets — multi-layer evidence matrix",
                  fontsize=12, weight="bold", y=0.995)
    save(fig, "Figure_3_tier1B_evidence_matrix")


# ────────────────────────────────────────────────────────────────────────────
# FIGURE 4 — Multi-causal + multi-protein cluster exemplar
# ────────────────────────────────────────────────────────────────────────────
def figure4_multicausal_cluster():
    """4 panel: APOE multi-causal recovery, LPA fragmentation, C1S/C1R shared causal,
    FES/FURIN ambiguous."""
    abf_df = pl.read_csv(ABF, separator="\t")
    susie_df = pl.read_csv(SUSIE, separator="\t")
    pqtl_df = pl.read_csv(ROOT / "results/coloc/pqtl_pqtl_cluster_coloc.tsv", separator="\t")

    fig, axes = plt.subplots(2, 2, figsize=(13, 9))

    # Panel A: APOE — abf no_coloc → SuSiE recovery
    apoe_abf = abf_df.filter(pl.col("gene") == "APOE").row(0, named=True)
    apoe_su = susie_df.filter(pl.col("gene") == "APOE").row(0, named=True)
    ax = axes[0, 0]
    cats = ["coloc.abf\nPP.H4", "coloc.abf\nPP.H3", "coloc.susie\nmax PP.H4"]
    vals = [apoe_abf["PP.H4"], apoe_abf["PP.H3"], apoe_su["max_pair_PP.H4"]]
    colors = ["#FBBF24", "#94A3B8", "#10B981"]
    bars = ax.bar(cats, vals, color=colors, edgecolor="black")
    for b, v in zip(bars, vals):
        ax.text(b.get_x() + b.get_width()/2, b.get_height() + 0.02,
                 f"{v:.3f}", ha="center", fontsize=9)
    ax.set_ylim(0, 1.15); ax.set_ylabel("Posterior probability"); ax.set_title(
        "(A) APOE — coloc.susie multi-causal recovery\n(coloc.abf PP.H3-dominant → SuSiE PP.H4=1.000)",
        fontsize=10, weight="bold")

    # Panel B: LPA fragmentation
    lpa_abf = abf_df.filter(pl.col("gene") == "LPA").row(0, named=True)
    lpa_su = susie_df.filter(pl.col("gene") == "LPA").row(0, named=True)
    ax = axes[0, 1]
    cats = ["coloc.abf\nPP.H4", "coloc.abf\nPP.H3", "coloc.susie\nmax PP.H4"]
    vals = [lpa_abf["PP.H4"], lpa_abf["PP.H3"], lpa_su["max_pair_PP.H4"]]
    colors = ["#10B981", "#94A3B8", "#F87171"]
    bars = ax.bar(cats, vals, color=colors, edgecolor="black")
    for b, v in zip(bars, vals):
        ax.text(b.get_x() + b.get_width()/2, b.get_height() + 0.02,
                 f"{v:.3f}", ha="center", fontsize=9)
    ax.text(0.5, 0.85,
             f"SuSiE found {lpa_su['cs_pqtl']} pQTL × {lpa_su['cs_cad']} CAD\ncredible sets ({lpa_su['cs_pairs']} pairs)\n→ fragmentation under inadequate LD",
             transform=ax.transAxes, fontsize=8, style="italic", ha="center",
             bbox=dict(boxstyle="round,pad=0.4", facecolor="white", edgecolor="gray", alpha=0.8))
    ax.set_ylim(0, 1.15); ax.set_ylabel("Posterior probability"); ax.set_title(
        "(B) LPA — SuSiE LD-mismatch fragmentation\n(1000G EUR fallback inadequate; coloc.abf primary)",
        fontsize=10, weight="bold")

    # Panel C: C1S/C1R complement — shared causal (locus-level)
    c1 = pqtl_df.filter(pl.col("g1") == "C1S").row(0, named=True)
    ax = axes[1, 0]
    cats = ["pQTL-pQTL\nPP.H4\n(C1S × C1R)", "pQTL-pQTL\nPP.H3", "Decision"]
    vals = [c1["PP.H4"], c1["PP.H3"], None]
    colors = ["#10B981", "#94A3B8", "white"]
    bars = ax.bar(cats[:2], vals[:2], color=colors[:2], edgecolor="black")
    for b, v in zip(bars, vals[:2]):
        ax.text(b.get_x() + b.get_width()/2, b.get_height() + 0.02,
                 f"{v:.3f}", ha="center", fontsize=9)
    ax.text(2, 0.5, "shared\ncausal\nlikely\n(H4/H3=204)\n→\nlocus-level\nclaim only",
             ha="center", va="center", fontsize=10, weight="bold",
             bbox=dict(boxstyle="round,pad=0.6", facecolor="#FBBF24", edgecolor="black", alpha=0.85))
    ax.set_ylim(0, 1.15); ax.set_ylabel("Posterior probability")
    ax.set_xticks([0, 1, 2]); ax.set_xticklabels(cats)
    ax.set_title("(C) 12 C1S/C1R complement — shared causal locus\n(no gene-level target claim)",
                  fontsize=10, weight="bold")

    # Panel D: FES/FURIN ambiguous
    ff = pqtl_df.filter(pl.col("g1") == "FES").row(0, named=True)
    ax = axes[1, 1]
    cats = ["pQTL-pQTL\nPP.H4\n(FES × FURIN)", "pQTL-pQTL\nPP.H3", "Decision"]
    vals = [ff["PP.H4"], ff["PP.H3"], None]
    colors = ["#FBBF24", "#94A3B8", "white"]
    bars = ax.bar(cats[:2], vals[:2], color=colors[:2], edgecolor="black")
    for b, v in zip(bars, vals[:2]):
        ax.text(b.get_x() + b.get_width()/2, b.get_height() + 0.02,
                 f"{v:.3f}", ha="center", fontsize=9)
    ax.text(2, 0.5, "ambiguous\n(H4/H3=3.9)\n→\nFES retained\nwith cluster\nflag;\nFURIN no-coloc",
             ha="center", va="center", fontsize=9, weight="bold",
             bbox=dict(boxstyle="round,pad=0.6", facecolor="#FCD34D", edgecolor="black", alpha=0.85))
    ax.set_ylim(0, 1.15); ax.set_ylabel("Posterior probability")
    ax.set_xticks([0, 1, 2]); ax.set_xticklabels(cats)
    ax.set_title("(D) 15q26 FES/FURIN — ambiguous cluster\n(FES Tier 1B with cluster flag; FURIN Tier 3)",
                  fontsize=10, weight="bold")

    fig.suptitle("Figure 4. Multi-causal recovery and multi-protein cluster exemplars",
                  fontsize=13, weight="bold", y=1.00)
    plt.tight_layout()
    save(fig, "Figure_4_multicausal_cluster_exemplar")


# ────────────────────────────────────────────────────────────────────────────
# SUPPLEMENTARY S4 — PCSK9 forest comparing UKB-PPP, deCODE, FinnGen
# ────────────────────────────────────────────────────────────────────────────
def figure_s4_pcsk9_forest():
    fdr = pl.read_csv(GENE_FDR, separator="\t").filter(pl.col("gene") == "PCSK9").row(0, named=True)
    fg = pl.read_csv(FINNGEN, separator="\t", infer_schema_length=10000)\
            .filter((pl.col("gene") == "PCSK9") & (pl.col("status") == "OK"))
    de = pl.read_csv(ROOT / "results/replication/decode_replication.tsv", separator="\t",
                       infer_schema_length=10000)\
            .filter((pl.col("gene") == "PCSK9") & (pl.col("status") == "OK"))

    fig, ax = plt.subplots(figsize=(10, 5))
    rows = []
    rows.append(("UKB-PPP cis-pQTL → Aragam CAD (Wald)", fdr["wald_beta"], fdr["wald_se"], "#3B82F6"))
    for r in fg.iter_rows(named=True):
        ep = r["endpoint"]
        rows.append((f"FinnGen R12 {ep}", r["beta_finngen"]/fdr["beta_x"],
                     abs(float(r["se_finngen"])/fdr["beta_x"]), "#10B981"))
    for r in de.iter_rows(named=True):
        rows.append((f"deCODE {r['aptamer'][:30]}", r["decode_beta_aligned"]/fdr["beta_x"],
                     abs(float(r["decode_se"])/fdr["beta_x"]), "#F59E0B"))

    n = len(rows)
    ys = np.arange(n)
    for i, (lbl, b, se, c) in enumerate(rows):
        b = float(b); se = float(se)
        ax.plot([b - 1.96*se, b + 1.96*se], [i, i], color=c, lw=2)
        ax.scatter([b], [i], s=80, color=c, edgecolor="black", zorder=3)
        ax.text(b + 1.96*se + 0.005, i, f"β={b:+.3f} (SE {se:.3f})",
                 va="center", fontsize=8.5)

    ax.axvline(0, color="black", lw=1, linestyle="--", alpha=0.5)
    ax.set_yticks(ys)
    ax.set_yticklabels([r[0] for r in rows], fontsize=9)
    ax.invert_yaxis()
    ax.set_xlabel("Wald β = β_outcome / β_exposure  (positive = ↑PCSK9 → ↑outcome)", fontsize=10)
    ax.set_title("Supplementary Figure S4. PCSK9 — anchor cross-platform replication\n"
                  "(UKB-PPP discovery + FinnGen R12 × 3 endpoints + deCODE SomaScan)",
                  fontsize=11, weight="bold")
    plt.tight_layout()
    save(fig, "Supp_Figure_S4_PCSK9_anchor_forest")


# ────────────────────────────────────────────────────────────────────────────
# SUPPLEMENTARY S2 — Cross-panel duplicate analyte concordance
# ────────────────────────────────────────────────────────────────────────────
def figure_s2_cross_panel_concordance():
    cp = pl.read_csv(ROOT / "results/mr/phase2/cad_aragam2022_ukbppp_cross_panel_concordance.tsv",
                       separator="\t")
    if len(cp) == 0:
        print("  Skip S2: no cross_panel_concordance file")
        return
    fig, ax = plt.subplots(figsize=(9, 4))
    genes = cp["gene"].to_list()
    n_a = cp["n_analytes"].to_list()
    or_min = [float(s.split("–")[0]) for s in cp["OR_range"].to_list()]
    or_max = [float(s.split("–")[1]) for s in cp["OR_range"].to_list()]
    ys = np.arange(len(genes))
    for i, (g, lo, hi) in enumerate(zip(genes, or_min, or_max)):
        c = "#10B981" if cp["all_same_direction"].to_list()[i] else "#F87171"
        ax.plot([lo, hi], [i, i], color=c, lw=2.5)
        ax.scatter([lo, hi], [i, i], s=50, color=c, edgecolor="black", zorder=3)
    ax.axvline(1.0, color="black", lw=0.8, linestyle="--", alpha=0.5)
    ax.set_yticks(ys); ax.set_yticklabels(genes); ax.invert_yaxis()
    ax.set_xlabel("OR per 1 SD higher (range across cross-panel analytes)")
    ax.set_title("Supplementary Figure S2. Cross-panel duplicate analyte concordance",
                  fontsize=11, weight="bold")
    plt.tight_layout()
    save(fig, "Supp_Figure_S2_cross_panel_concordance")


# ────────────────────────────────────────────────────────────────────────────
# Main
# ────────────────────────────────────────────────────────────────────────────
def main() -> int:
    print("Rendering main figures...")
    figure1_pipeline()
    figure2_volcano()
    figure3_tier1b_evidence()
    figure4_multicausal_cluster()
    print("\nRendering supplementary figures...")
    figure_s4_pcsk9_forest()
    figure_s2_cross_panel_concordance()
    print(f"\nAll figures saved to: {FIG_DIR}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
