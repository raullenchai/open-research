#!/usr/bin/env python3
"""
Generates Figure 3 for the Short Paper:
  `ai_galactic_algorithms/figures/fig_anti_galactic_primal_dual_gate.png` (and `.pdf`)
Illustrating how `Arm C` (Primal-Dual Concrete-Envelope + Conservation Certificate Gate)
prevents Galactic Algorithms, certifies mathematical walls ("IMPOSSIBLE!"), and still
accepts genuine practical subexponential breakthroughs (`Native Index Calculus 2^64 << 2^144`).
"""
from __future__ import annotations
import json
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
FIG_DIR = os.path.abspath(os.path.join(HERE, "..", "figures"))
JSON_PATH = os.path.join(FIG_DIR, "anti_galactic_primal_dual_audit.json")


def main():
    assert os.path.exists(JSON_PATH), f"Missing {JSON_PATH}"
    with open(JSON_PATH, "r", encoding="utf-8") as f:
        d = json.load(f)

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.5,
        "axes.titlesize": 11.2,
        "axes.titleweight": "bold",
        "axes.labelsize": 10.0,
    })

    fig, ax = plt.subplots(figsize=(13.2, 5.8))
    fig.patch.set_facecolor("white")

    dlp_floor = d["zlift_dlp_floor_256"]["floor_log2"]
    ecc_floor = d["kummer_ecdlp_floor_256"]["floor_log2"]
    nat_ic = d["native_fp_index_calculus_256"]

    rows = [
        {
            "label": "5. Native Char-p Index Calculus on F_p^*\n    [Positive Control: SAME L_p[1/2] Class!]",
            "base": 144.0,
            "dual_floor": None,
            "actual": nat_ic,
            "verdict": f"✓ PRIMAL ACCEPTED: 2^{nat_ic:.1f} << 2^144.0 (-{144.0 - nat_ic:.1f}b faster!)",
            "col": "#16a34a",
        },
        {
            "label": "4. GalacticDLP on F_p^* (Carry-Free Z-Lift)\n    [L_p[1/2] Asymptotic Tax-Shelter]",
            "base": 144.0,
            "dual_floor": dlp_floor,
            "actual": 400.80,
            "verdict": f"✗ DUAL WALL CERTIFIED: Floor >= 2^{dlp_floor:.1f} (Actual 2^400.8) >> 2^144 -> STOP!",
            "col": "#dc2626",
        },
        {
            "label": "3. Prime-Field ECDLP (secp256k1 Z-Lift)\n    [Kummer-192^a L_ell[1/2, 2] Paradigm]",
            "base": 144.0,
            "dual_floor": ecc_floor,
            "actual": 540.83,
            "verdict": f"✗ DUAL WALL CERTIFIED: Floor >= 2^{ecc_floor:.1f} (Actual 2^540.8) >> 2^144 -> STOP!",
            "col": "#b91c1c",
        },
        {
            "label": "2. NP-Hard Density-1 Modular Subset-Sum\n    [Multi-Weight Combinatorial Homomorphism]",
            "base": 128.0,
            "dual_floor": 256.0,
            "actual": 405.8,  # 3^256 smooth Fourier stencil
            "verdict": "✗ DUAL WALL CERTIFIED: Z-Rank=b Forces >= 2^256.0 >> 2^128 MitM -> STOP!",
            "col": "#d97706",
        },
        {
            "label": "1. Unstructured 256-Bit Truth Table (Shannon)\n    [Black-Box f: {0,1}^256 -> {0,1}]",
            "base": 256.0,
            "dual_floor": 256.0,
            "actual": 512.0,  # Z-lift CRT 2^{2n}
            "verdict": "✗ GLOBAL IMPOSSIBILITY CERTIFIED: Shannon Floor >= 2^256 (Z-Lift 2^512) -> STOP!",
            "col": "#7c3aed",
        },
    ]

    y_pos = np.arange(len(rows))
    for i, r in enumerate(rows):
        # Plot classical baseline marker (vertical tick / dark bar outline)
        ax.barh(i, r["actual"], height=0.52, color=r["col"], alpha=0.25 if r["dual_floor"] else 0.88, zorder=2)
        if r["dual_floor"] is not None:
            # Solid bar up to the UNBREAKABLE mathematical Dual Lower Bound!
            ax.barh(i, r["dual_floor"], height=0.52, color=r["col"], alpha=0.88, zorder=3)
        # Plot classical target threshold vertical tick on that row:
        ax.plot([r["base"], r["base"]], [i - 0.33, i + 0.33], color="#111827", linewidth=2.6, zorder=5)
        ax.scatter([r["base"]], [i], color="#facc15", edgecolor="#111827", s=60, zorder=6)

        ax.text(
            max(r["actual"], r["base"]) + 12.0,
            i,
            r["verdict"],
            va="center",
            ha="left",
            fontsize=8.8,
            fontweight="bold",
            color=r["col"],
        )

    legend_handles = [
        Patch(facecolor="#111827", edgecolor="#facc15", label="Classical Target Gate at n=256 (● Black Bar: 2^128 / 2^144 / 2^256)"),
        Patch(facecolor="#dc2626", alpha=0.88, label="Proven Unbreakable Dual Lower-Bound Certificate B_wall (Blocks Galactic Search!)"),
        Patch(facecolor="#dc2626", alpha=0.25, label="Remaining Gap to Stripped Upper Bound (e.g. 2^400.8 / 2^540.8)"),
        Patch(facecolor="#16a34a", alpha=0.88, label="Accepted Practical Subexponential Algorithm (Beats Classical Gate at n=256!)"),
    ]

    ax.set_yticks(y_pos)
    ax.set_yticklabels([r["label"] for r in rows], fontsize=9.1)
    ax.set_xlim(0, 1360)
    ax.set_ylim(-0.6, 5.55)
    ax.set_xlabel("log2(Physical Bit-Operations) at Cryptographic Anchor Scale n_0 = 256 Bits")
    ax.set_title("Arm-C Primal-Dual Alignment Gate: Certifying Mathematical Walls ('Impossible!') vs. Accepting Real Speedups")
    ax.grid(axis="x", linestyle=":", alpha=0.5, zorder=0)
    ax.legend(handles=legend_handles, loc="upper right", fontsize=8.1, framealpha=0.96)

    plt.tight_layout()
    png_out = os.path.join(FIG_DIR, "fig_anti_galactic_primal_dual_gate.png")
    pdf_out = os.path.join(FIG_DIR, "fig_anti_galactic_primal_dual_gate.pdf")
    fig.savefig(png_out, dpi=240)
    fig.savefig(pdf_out)
    print(f"[PASS] Saved Figure 3:\n  PNG: {png_out}\n  PDF: {pdf_out}")


if __name__ == "__main__":
    main()
