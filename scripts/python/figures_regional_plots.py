"""v0.3+ — Regional association plots (locuscompare-style) for Tier 1B candidates + anchors.

Literature-style figure: UKB-PPP pQTL and Aragam CAD -log10(p) Manhattan +
locuscompare scatter within a ±200 kb (or ±500 kb) window.
"""
from __future__ import annotations

import math
from pathlib import Path

import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
import polars as pl

ROOT = Path("/Users/apple/Desktop/gwas")
LOCI_DIR = ROOT / "data/loci"
FIG_DIR = ROOT / "results/manuscript/figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "savefig.dpi": 300,
    "figure.dpi": 100,
    "font.family": "DejaVu Sans",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "pdf.fonttype": 42,
})


def regional_plot(gene: str, lead_pos_grch37: int, window_kb: int = 200,
                   savename: str = None) -> None:
    """3-panel: pQTL Manhattan, CAD Manhattan, locuscompare scatter."""
    fp = LOCI_DIR / f"{gene}__cad_locus.parquet"
    if not fp.exists():
        print(f"  Skip {gene}: parquet missing")
        return

    df = pl.read_parquet(fp)
    df = df.with_columns([
        (-pl.col("log10p_pqtl")).abs().alias("neg_log10p_pqtl"),  # log10p_pqtl is already -log10(p) per UKB-PPP
        (-pl.col("p_aragam").log10()).alias("neg_log10p_cad"),
    ])
    # log10p_pqtl was originally LOG10P from UKB-PPP REGENIE = -log10(p), so abs() OK; but check sign
    # Actually log10p_pqtl in our parquet is the raw LOG10P from REGENIE (positive number = -log10(p))
    df = df.with_columns(pl.col("log10p_pqtl").alias("neg_log10p_pqtl"))

    win_lo = lead_pos_grch37 - window_kb * 1000
    win_hi = lead_pos_grch37 + window_kb * 1000
    sub = df.filter((pl.col("pos_grch37") >= win_lo) & (pl.col("pos_grch37") <= win_hi))
    if len(sub) < 50:
        print(f"  Skip {gene}: only {len(sub)} SNPs in ±{window_kb}kb")
        return

    # Lead variant (highest pQTL -log10p)
    lead_idx = sub["neg_log10p_pqtl"].arg_max()
    lead = sub.row(lead_idx, named=True)

    # Color by physical distance from lead (proxy for LD when no LD data)
    sub = sub.with_columns(
        (pl.col("pos_grch37") - lead["pos_grch37"]).abs().alias("dist_from_lead")
    )

    fig, axes = plt.subplots(3, 1, figsize=(10, 9), sharex=False,
                              gridspec_kw={"height_ratios": [1.2, 1.2, 1.4]})

    # PANEL A: pQTL Manhattan
    ax = axes[0]
    pos_mb = sub["pos_grch37"].to_numpy() / 1e6
    pq_y = sub["neg_log10p_pqtl"].to_numpy()
    # Color by distance from lead — proxy for LD
    dist = sub["dist_from_lead"].to_numpy()
    norm_dist = np.clip(dist / (window_kb * 1000), 0, 1)
    colors = plt.cm.coolwarm(1 - norm_dist)  # close to lead = red
    ax.scatter(pos_mb, pq_y, s=15, c=colors, alpha=0.7, edgecolor="none")
    # Lead variant
    ax.scatter(lead["pos_grch37"]/1e6, lead["neg_log10p_pqtl"], s=130,
                color="#7C3AED", marker="D", edgecolor="black", linewidth=1.2, zorder=5,
                label=f"Lead: {lead['snp_pqtl']}")
    ax.axhline(-math.log10(5e-8), color="gray", lw=0.7, linestyle="--", alpha=0.6)
    ax.text(ax.get_xlim()[1], -math.log10(5e-8), "  p=5×10⁻⁸",
             va="bottom", fontsize=8, color="gray", style="italic")
    ax.set_ylabel(r"$-\log_{10}\,p$" + "\n(UKB-PPP pQTL)", fontsize=10)
    ax.set_title(f"(a) cis-pQTL: {gene} (UKB-PPP Olink) — chr{lead['chr']}:{int(win_lo/1e6):.1f}–{int(win_hi/1e6):.1f} Mb",
                  fontsize=10, weight="bold")
    ax.legend(loc="upper right", fontsize=8)

    # PANEL B: CAD Manhattan
    ax = axes[1]
    cad_y = sub["neg_log10p_cad"].to_numpy()
    ax.scatter(pos_mb, cad_y, s=15, c=colors, alpha=0.7, edgecolor="none")
    cad_lead_idx = int(np.argmax(cad_y))
    cad_lead_pos = pos_mb[cad_lead_idx]
    ax.scatter(cad_lead_pos, cad_y[cad_lead_idx], s=130,
                color="#10B981", marker="s", edgecolor="black", linewidth=1.2, zorder=5,
                label=f"CAD top: chr{lead['chr']}:{int(cad_lead_pos*1e6)}")
    # mark pQTL lead position with dashed vline for visual cross-reference
    ax.axvline(lead["pos_grch37"]/1e6, color="#7C3AED", lw=0.9, linestyle=":", alpha=0.7)
    ax.axhline(-math.log10(5e-8), color="gray", lw=0.7, linestyle="--", alpha=0.6)
    ax.text(ax.get_xlim()[1], -math.log10(5e-8), "  p=5×10⁻⁸",
             va="bottom", fontsize=8, color="gray", style="italic")
    ax.set_ylabel(r"$-\log_{10}\,p$" + "\n(Aragam 2022 CAD)", fontsize=10)
    ax.set_xlabel(f"Genomic position chr{lead['chr']} (GRCh37, Mb)", fontsize=10)
    ax.set_title(f"(b) Outcome GWAS: CAD (Aragam 2022 European, n_case=181,522)",
                  fontsize=10, weight="bold")
    ax.legend(loc="upper right", fontsize=8)

    # PANEL C: locuscompare scatter
    ax = axes[2]
    ax.scatter(pq_y, cad_y, s=18, c=colors, alpha=0.7, edgecolor="none")
    ax.scatter([lead["neg_log10p_pqtl"]], [sub.row(lead_idx, named=True)["neg_log10p_cad"]],
                s=160, color="#7C3AED", marker="D", edgecolor="black", linewidth=1.5, zorder=5,
                label=f"pQTL lead: {lead['snp_pqtl']}")
    ax.set_xlabel(r"$-\log_{10}\,p$ (UKB-PPP cis-pQTL)", fontsize=10)
    ax.set_ylabel(r"$-\log_{10}\,p$ (Aragam CAD)", fontsize=10)
    ax.set_title(f"(c) locuscompare: pQTL vs CAD signal at this locus",
                  fontsize=10, weight="bold")
    ax.legend(loc="upper left", fontsize=8)
    ax.grid(alpha=0.3)

    # Color legend (distance from lead)
    sm = plt.cm.ScalarMappable(cmap="coolwarm_r",
                                 norm=plt.Normalize(vmin=0, vmax=window_kb))
    cb = fig.colorbar(sm, ax=axes[2], shrink=0.5, pad=0.02, location="right")
    cb.set_label("Distance from\nlead variant (kb)", fontsize=8)

    fig.suptitle(f"Regional association plot — {gene} cis-pQTL × CAD\n(±{window_kb} kb window, GRCh37)",
                  fontsize=12, weight="bold", y=1.00)
    plt.tight_layout()

    out = FIG_DIR / f"{savename or gene}.png"
    fig.savefig(out, bbox_inches="tight")
    fig.savefig(out.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(fig)
    print(f"  saved: {out.name} + .pdf")


def main():
    # Read tier table to get lead pos
    fdr = pl.read_csv(ROOT / "results/mr/phase2/cad_aragam2022_ukbppp_fdr_gene.tsv", separator="\t")

    targets = [
        ("TIMP2", 200, "Figure_5_regional_plot_TIMP2"),     # ⭐ headline — the gene in the literature figure
        ("PCSK9", 200, "Supp_Figure_S5a_regional_PCSK9"),    # anchor exemplar
        ("CELSR2", 200, "Supp_Figure_S5b_regional_CELSR2"),  # 1p13 canonical
        ("APOE", 200, "Supp_Figure_S5c_regional_APOE"),      # multi-causal canonical
        ("FES", 500, "Supp_Figure_S5d_regional_FES_FURIN"),  # 15q26 cluster — wide window
    ]

    print("Rendering regional association plots (locuscompare-style)...\n")
    for gene, win, savename in targets:
        row = fdr.filter(pl.col("gene") == gene)
        if len(row) == 0:
            print(f"  Skip {gene}: not in FDR table")
            continue
        lead_pos = int(row[0, "lead_pos_hg19"])
        print(f"{gene}  (lead {lead_pos}, ±{win} kb)")
        regional_plot(gene, lead_pos, window_kb=win, savename=savename)

    print(f"\nAll regional plots saved to: {FIG_DIR}")


if __name__ == "__main__":
    main()
