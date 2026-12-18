#!/usr/bin/env python3
"""
Generates Figure 3 for the Paper:
  `ai_galactic_algorithms/figures/fig_10_family_galactic_sweep.png` (and `.pdf`)
Showcasing 8 Iconic Classic Problems across CS, Math, Chaos Theory, Hardware Systems,
Cryptography, and Geometry artificially manufactured into deterministic subexponential L[1/2].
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
JSON_PATH = os.path.join(FIG_DIR, "ten_family_galactic_sweep.json")


def main():
    assert os.path.exists(JSON_PATH), f"Missing {JSON_PATH}; run verify_universal_galactic_compiler.py first!"
    with open(JSON_PATH, "r", encoding="utf-8") as f:
        data = json.load(f)

    all_grid_ns = [int(x) for x in data["grid_ns"]]
    grid_ns = [n for n in all_grid_ns if n <= 24576] or all_grid_ns
    fams = data["families"]

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.5,
        "axes.titlesize": 10.9,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.8,
    })

    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(14.4, 5.5), gridspec_kw={"width_ratios": [1.16, 1.0]}
    )
    fig.patch.set_facecolor("white")

    # Display top-to-bottom: R8, R7, R6 (Algebraic Curves) then R5..R1 (CS/Math/Chaos Classics)
    # Wait: let's display top-to-bottom R1..R8 so R1..R5 are top or R6..R8 top!
    # Putting R6, R7, R8 at top (indices 5..7) and R1..R5 below (indices 0..4) with a clean divider corridor:
    by_id = {r["id"]: r for r in fams}
    display_ids_bottom_to_top = ["R5", "R4", "R3", "R2", "R1", "R8", "R7", "R6"]
    ordered = [by_id[fid] for fid in display_ids_bottom_to_top]
    y_pos = np.array([i if i < 5 else i + 0.85 for i in range(len(ordered))], dtype=float)

    short_labels = {
        "R1": r"[R1] $2^n$-Node Graph & DH (Det. Uncond.) [Live]",
        "R2": "[R2] Fibonacci Sequence & Pell's Equation [Live]",
        "R3": "[R3] Arnold's Chaotic Cat Map & Chaos [Live]",
        "R4": "[R4] 3-Tap LFSR Stream Generator Jump [Live]",
        "R5": "[R5] 6D Symplectic Matrix Rotation Angle",
        "R6": "[R6] Bitcoin & HTTPS Curves (secp256k1, P-256)",
        "R7": r"[R7] Fixed-Genus-2 Riemann Surfaces ($y^2 = f_5(x)$)",
        "R8": "[R8] Fixed-Genus-3 Plane Quartics (Klein deg-4)",
    }

    exp_vals = [r["exp_256"] for r in ordered]
    tax_vals = [r["cost_256"] - r["exp_256"] for r in ordered]
    colors_tax = ["#d94841" if r["category"] == "Pure-Exp" else "#2563eb" for r in ordered]

    ax1.barh(y_pos, exp_vals, height=0.62, color="#1f2937", zorder=3)
    ax1.barh(y_pos, tax_vals, left=exp_vals, height=0.62, color=colors_tax, alpha=0.91, zorder=3)

    legend_handles = [
        Patch(facecolor="#1f2937", label=r"Textbook Exponential Search ($2^{101.3}$ to $2^{144.0}$)"),
        Patch(facecolor="#d94841", alpha=0.91, label=r"Galactic Tax: Fixed-Genus Curves (Zero Prior $L[1/2]$)"),
        Patch(facecolor="#2563eb", alpha=0.91, label="Galactic Tax: CS, Number-Theory & Chaos Classics"),
    ]

    for idx, r in enumerate(ordered):
        c_tot = r["cost_256"]
        pen = r["penalty_256"]
        n_star = r["crossover_bits"]
        ax1.text(
            c_tot + 14.0,
            y_pos[idx],
            rf"$2^{{{c_tot:.1f}}}$  (+{pen:.0f}b tax | $n_*$={n_star:,d}b)",
            va="center",
            ha="left",
            fontsize=8.6,
            fontweight="bold",
            color="#991b1b" if r["category"] == "Pure-Exp" else "#1e3a8a",
        )

    ax1.axhline(4.925, color="#6b7280", linestyle="--", linewidth=1.1, zorder=2)
    ax1.text(
        1695, 5.05, "▲ Fixed-Genus Curves & Riemann Surfaces (Zero Prior L[1/2])",
        ha="right", va="bottom", fontsize=8.1, fontweight="bold", color="#991b1b",
    )
    ax1.text(
        1695, 4.80, r"▼ Classic CS, Math & Chaos (Det. Uncond. Regime = $\widetilde{O}(2^{n/2})$)",
        ha="right", va="top", fontsize=8.1, fontweight="bold", color="#1e3a8a",
    )

    ax1.set_yticks(y_pos)
    ax1.set_yticklabels([short_labels[r["id"]] for r in ordered], fontsize=8.9)
    ax1.set_xlabel(r"$\log_2(\mathrm{Physical\ Bit\text{-}Ops})$ at 256-Bit Problem Scale")
    ax1.set_title(r"(a) 8 Classic Problems Manufactured Into Subexponential $L[1/2]$")
    ax1.set_xlim(0, 1720)
    ax1.set_ylim(-0.6, 10.15)
    ax1.grid(axis="x", linestyle=":", alpha=0.5, zorder=0)
    ax1.legend(handles=legend_handles, loc="upper right", ncol=1, fontsize=8.0, framealpha=0.96)

    # ---------------- RIGHT PANEL: Multi-Scale Asymptotic Crossover Curves ----------------
    x_max = max(float(max(grid_ns)), 22800.0)
    ns_dense = np.linspace(256.0, x_max, 240)
    exp_rho = 0.5 * ns_dense + 2.0 * np.log2(ns_dense)
    exp_diem = (1.0 / 3.0) * ns_dense + 2.0 * np.log2(ns_dense)

    ax2.axvspan(256, 700, color="#fef3c7", alpha=0.80, zorder=1, label="Real-World Scale (256–512b)")
    ax2.plot(ns_dense, exp_rho, "k--", linewidth=1.8, label=r"Textbook $\widetilde{O}(2^{n/2})$: Bidirectional BFS / $\rho$", zorder=3)
    ax2.plot(ns_dense, exp_diem, color="#6b7280", linestyle=":", linewidth=1.6, label=r"Textbook $\widetilde{O}(2^{n/3})$: Plane-Quartic Search", zorder=2)

    curve_styles = [
        ("R1", "#2563eb", "-o", "R1–R5: Graph BFS, Fibonacci, Chaos, LFSR", f"{by_id['R1']['crossover_bits']:,d}–{by_id['R5']['crossover_bits']:,d}"),
        ("R6", "#dc2626", "-^", "R6: Bitcoin & HTTPS Elliptic Curves", f"{by_id['R6']['crossover_bits']:,d}"),
        ("R7", "#9333ea", "-v", "R7: Genus-2 Riemann Surfaces ($g=2$)", f"{by_id['R7']['crossover_bits']:,d}"),
        ("R8", "#be123c", "-P", "R8: Genus-3 Smooth Plane Quartics ($g=3$)", f"{by_id['R8']['crossover_bits']:,d}"),
    ]

    for fid, col, fmt, lbl, nstar_lbl in curve_styles:
        rec = by_id[fid]
        pts_x = [n for n in grid_ns if str(int(n)) in rec["curve_gal"]]
        pts_y = [rec["curve_gal"][str(int(n))] for n in pts_x]
        nx = float(rec["crossover_bits"])
        ny = rec["exp_slope"] * nx + 2.0 * np.log2(nx)
        plot_x, plot_y = list(pts_x), list(pts_y)
        if nx > max(pts_x):
            plot_x.append(nx)
            plot_y.append(ny)
        ax2.plot(
            plot_x, plot_y, fmt, color=col, linewidth=2.0, markersize=4.6,
            label=rf"{lbl} [$n_*$={nstar_lbl}b]", zorder=4,
        )
        if nx <= x_max:
            ax2.scatter([nx], [ny], marker="*", s=175, color="#facc15", edgecolor="black", linewidth=0.95, zorder=6)

    ax2.set_xlim(0, x_max * 1.03)
    ax2.set_ylim(0, 9000)
    ax2.set_xlabel("Problem State / Secret Bit-Length $n$ (bits)")
    ax2.set_ylabel(r"$\log_2(\mathrm{Physical\ Bit\text{-}Ops})$")
    ax2.set_title(r"(b) Crossover Scale $n_*$ vs. Textbook Search")
    ax2.grid(True, linestyle=":", alpha=0.5, zorder=0)
    ax2.legend(loc="upper left", fontsize=7.9, framealpha=0.95)

    plt.tight_layout()
    png_out = os.path.join(FIG_DIR, "fig_10_family_galactic_sweep.png")
    pdf_out = os.path.join(FIG_DIR, "fig_10_family_galactic_sweep.pdf")
    fig.savefig(png_out, dpi=240)
    fig.savefig(pdf_out)
    print(f"[PASS] Saved Figure 3:\n  PNG: {png_out}\n  PDF: {pdf_out}")


if __name__ == "__main__":
    main()
