#!/usr/bin/env python3
"""
Generates Figure 2 for the Paper:
  `ai_galactic_algorithms/figures/fig_secp256k1_two_regime_waterfall.png` (and `.pdf`)
Plain-English visual dissection of 256-bit Bitcoin ECDLP:
  Layer 1 (Removable Verifier Proof Fat) vs. Layer 2 (Unrolled-Clock Conservation Bedrock).
"""
from __future__ import annotations
import json
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
FIG_DIR = os.path.abspath(os.path.join(HERE, "..", "figures"))
P2_JSON = os.path.join(FIG_DIR, "pipeline2_18_benchmark_dual_audit.json")


def main():
    os.makedirs(FIG_DIR, exist_ok=True)
    dual_floor_g4 = 377.90
    if os.path.exists(P2_JSON):
        with open(P2_JSON, "r", encoding="utf-8") as f:
            for rec in json.load(f).get("benchmarks", []):
                if rec.get("id") in ("G4b/R6", "G4/R6", "G4/A1") and rec.get("dual_floor_log2") is not None:
                    dual_floor_g4 = float(rec["dual_floor_log2"])

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.8,
        "axes.titlesize": 11.0,
        "axes.titleweight": "bold",
        "axes.labelsize": 10.0,
    })

    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(13.9, 4.9), gridspec_kw={"width_ratios": [1.22, 1.0]}
    )
    fig.patch.set_facecolor("white")

    stages = [
        "Zhang\nRaw Lean 4\nProof",
        "Kiltz et al.\nRaw 2-Stage\nProof",
        "Cypher\nStack\nConstant Opt.",
        "Pass 4\nPaired\nPrimes",
        "Pass 9\nSparse\nWave Grid",
        "Pass 14\nBedrock\nLimit",
        "Proven\nParadigm\nLower Bound",
        "Classical\nPollard ρ\nSearch",
    ]
    vals = [7971.0, 6500.0, 896.2, 612.4, 551.8, 540.83, dual_floor_g4, 144.0]
    cols = ["#991b1b", "#b91c1c", "#d97706", "#2563eb", "#1d4ed8", "#1e3a8a", "#7c3aed", "#16a34a"]

    x = np.arange(len(stages))
    ax1.bar(x, vals, width=0.58, color=cols, alpha=0.91, zorder=3)
    ax1.set_yscale("log")
    ax1.set_ylim(80, 17500)

    bar_labels = [
        r"$\sim 2^{7,971}$",
        r"$> 2^{6,500}$",
        r"$2^{896.2}$",
        r"$2^{612.4}$",
        r"$2^{551.8}$",
        r"$2^{540.83}$",
        rf"$2^{{{dual_floor_g4:.2f}}}$",
        r"$2^{144.0}$",
    ]
    for xi, (v, bl) in enumerate(zip(vals, bar_labels)):
        ax1.text(
            xi, v * 1.13, bl,
            ha="center", va="bottom", fontsize=8.8, fontweight="bold", color=cols[xi],
        )

    ax1.axhline(540.83, color="#1e3a8a", linestyle="--", linewidth=1.2, alpha=0.7, zorder=2)
    ax1.axhline(144.0, color="#16a34a", linestyle="-.", linewidth=1.4, alpha=0.85, zorder=2)

    ax1.annotate(
        "Layer 1: ~6,000+ bits of lazy\nLean-4 'Proof Fat' evaporate",
        xy=(2.0, 1420), xytext=(1.60, 4300),
        fontsize=8.6, fontweight="bold", color="#991b1b",
        arrowprops=dict(arrowstyle="->", color="#991b1b", lw=1.35),
    )
    ax1.annotate(
        "Layer 2: Solid Granite Wall\n(+396.8b unrolled-clock tax above ρ)",
        xy=(5.0, 860), xytext=(3.05, 2250),
        fontsize=8.6, fontweight="bold", color="#1e3a8a",
        arrowprops=dict(arrowstyle="->", color="#1e3a8a", lw=1.35),
    )

    ax1.set_xticks(x)
    ax1.set_xticklabels(stages, fontsize=8.2)
    ax1.set_ylabel(r"Exponent $\log_2(\mathrm{Bit\text{-}Ops})$ at 256-Bit Scale [Log Axis]")
    ax1.set_title("(a) Drilling Through a Galactic Proof: Soft Fat vs. Hard Bedrock")
    ax1.grid(axis="y", which="both", linestyle=":", alpha=0.45, zorder=0)

    parts_lbl = [
        "Unrolled Integer & Prime Stitching",
        "14D Complex Wave Sampling",
        "4D Curve Algebraic Branching",
        "14D Dual-Grid Stencil",
        "Subspace Probes & Bookkeeping",
    ]
    part_bits = [242.22, 150.12, 75.85, 56.00, 16.64]
    assert abs(sum(part_bits) - 540.83) < 1e-9
    p_cols = ["#1e40af", "#2563eb", "#db2777", "#0891b2", "#d97706"]

    left_acc = 0.0
    for pb, pl, pc in zip(part_bits, parts_lbl, p_cols):
        ax2.barh(
            [1], [pb], left=[left_acc], height=0.44, color=pc,
            edgecolor="white", linewidth=1.2, label=f"{pl}: {pb:.2f}b"
        )
        if pb >= 50.0:
            ax2.text(
                left_acc + 0.5 * pb, 1, f"{pb:.2f}b",
                ha="center", va="center", color="white", fontweight="bold", fontsize=8.0,
            )
        else:
            ax2.annotate(
                f"{pb:.2f}b",
                xy=(left_acc + 0.5 * pb, 1.22),
                xytext=(left_acc - 10.0, 1.40),
                ha="center", va="bottom", color=pc, fontweight="bold", fontsize=8.1,
                arrowprops=dict(arrowstyle="->", color=pc, lw=1.1),
            )
        left_acc += pb

    ax2.barh([0], [144.0], height=0.44, color="#16a34a", edgecolor="white", linewidth=1.2)
    ax2.text(
        154.0, 0, r"$2^{144.00}$ bit-ops (Classical Pollard $\rho$)",
        va="center", ha="left", fontweight="bold", color="#15803d", fontsize=9.2,
    )
    ax2.text(
        549.0, 1, "$2^{540.83}$\nTotal",
        va="center", ha="left", fontweight="bold", color="#1e3a8a", fontsize=9.4,
    )

    ax2.set_yticks([0, 1])
    ax2.set_yticklabels(["Classical\nSearch", "Fat-Stripped\nBedrock"], fontsize=9.6, fontweight="bold")
    ax2.set_xlim(0, 655)
    ax2.set_ylim(-0.55, 2.25)
    ax2.set_xlabel(r"Where the Water Bulges Out: $\log_2(\mathrm{Physical\ Bit\text{-}Ops})$ at 256 Bits")
    ax2.set_title("(b) Exact 540.83-Bit Unrolled-Clock Translation Bill")
    ax2.grid(axis="x", linestyle=":", alpha=0.5, zorder=0)
    ax2.legend(loc="upper right", ncol=1, fontsize=8.0, framealpha=0.95)

    plt.tight_layout()
    png_out = os.path.join(FIG_DIR, "fig_secp256k1_two_regime_waterfall.png")
    pdf_out = os.path.join(FIG_DIR, "fig_secp256k1_two_regime_waterfall.pdf")
    fig.savefig(png_out, dpi=240)
    fig.savefig(pdf_out)
    print(f"[PASS] Saved Figure 2:\n  PNG: {png_out}\n  PDF: {pdf_out}")


if __name__ == "__main__":
    main()
