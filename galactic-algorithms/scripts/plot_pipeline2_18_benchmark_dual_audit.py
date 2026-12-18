#!/usr/bin/env python3
"""
Generates Figure 4 for the Paper:
  `ai_galactic_algorithms/figures/fig_pipeline2_18_benchmark_dual_audit.png` (and `.pdf`)
A zero-centered Symmetric Primal-Dual Impossibility Gate visual across all 19 benchmarks
(G1-G4c, R7-R8, R1-R5, H1-H3, C1-C3) — zero internal "Pipeline I/II" jargon!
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
JSON_PATH = os.path.join(FIG_DIR, "pipeline2_18_benchmark_dual_audit.json")


def pretty_math_name(raw_id: str, raw_name: str, anchor: str) -> str:
    pretty_map = {
        "G1": r"Laser Matrix Mult. ($CW_5,\ \omega < 2.3712$)",
        "G2": r"Cogentic Rigorous Factoring ($L_N[1/3, 105]$)",
        "G3": "Anthropic Quantum Lattice SVP (Quasi-Poly)",
        "G4a": r"Zhang 1-Stage General ECDLP ($L_q[1/2,\ \sqrt{12}]$)",
        "G4b/R6": r"Kiltz 2-Stage General ECDLP ($L_\ell[1/2,\ 2]$)",
        "G4c": r"Paul Miller $j{=}0$ GLV ECDLP ($L_p[1/2,\ \sqrt{6}],\ 2^{619}$)",
        "R7": r"Fixed-Genus-2 Riemann Surfaces ($g = 2$)",
        "R8": r"Fixed-Genus-3 Smooth Plane Quartic Curves ($g = 3$)",
        "R1": r"$2^n$-Node Graph Search & Diffie–Hellman (Unrolled $\mathbb{Z}$)",
        "R2": "Modular Fibonacci Sequence & Pell's Equation",
        "R3": "Arnold's Chaotic Cat Map & Chebyshev Chaos",
        "R4": "Clock-Jumping 3-Tap LFSR Stream Generators",
        "R5": "6D Symplectic / Cyclotomic Matrix Rotations",
        "H1": r"$2^n$-Row Truth Table / Hypercube Search (Shannon)",
        "H2": "NP-Hard Knapsack / Modular Subset-Sum",
        "H3": "CSIDH-512 Post-Quantum Isogeny Walk",
        "C1": r"AlphaEvolve $4\times 4$ Complex Matrix Multiply",
        "C2": r"Native Char-$p$ Smooth Index Calculus (Diffie–Hellman)",
        "C3": r"Botrel Native $\mathbb{F}_p$ Orbit-Batch Cube-Root DLP (Dec 2026)",
    }
    nm = pretty_map.get(raw_id, raw_name)
    return f"[{raw_id}] {nm} [{anchor}]"


def main():
    assert os.path.exists(JSON_PATH), f"Missing {JSON_PATH}"
    with open(JSON_PATH, "r", encoding="utf-8") as f:
        recs = json.load(f)["benchmarks"]

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.2,
        "axes.titlesize": 11.2,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.8,
    })

    ordered = list(reversed(recs))
    y_pos = np.arange(len(ordered))

    fig, ax = plt.subplots(figsize=(14.8, 8.15))
    fig.patch.set_facecolor("white")

    group_colors = {
        "2026-AI": "#b91c1c",
        "2026-AI & Pure-Exp": "#b91c1c",
        "Pure-Exp": "#dc2626",
        "Det-Exp": "#2563eb",
        "Tier-1/2 Hard": "#7c3aed",
        "Positive-Control": "#16a34a",
    }

    ax.set_xscale("symlog", linthresh=50.0, linscale=1.15)

    for i, r in enumerate(ordered):
        tgt = r["target_log2"]
        act_delta = r["actual_log2"] - tgt
        col = group_colors[r["group"]]

        if r["verdict"] == "ACCEPTED":
            vis_delta = min(act_delta, -4.5)
            ax.barh(i, vis_delta, height=0.63, color=col, alpha=0.92, zorder=3)
            if r["id"] == "C1":
                lbl = r"✓ GREEN LIGHT ($\mathcal{D} = -0.03$b at $N=4$, $-0.18$b at $N=4096$: $48 < 49$ $\mathbb{C}$-mults) | Real-World Win"
            elif r["id"] == "C3":
                lbl = (
                    rf"✓ GREEN IN RAM ($\mathcal{{D}} = {act_delta:.2f}$b: $2^{{{r['actual_log2']:.2f}}} \ll 2^{{{tgt:.2f}}}$) | "
                    r"C++ crossover $39$b! Deployed 255b safe via $2^{95.5}$B RAM pebbling wall"
                )
            else:
                lbl = (
                    rf"✓ GREEN LIGHT ($\mathcal{{D}} = {act_delta:.2f}$b: $2^{{{r['actual_log2']:.2f}}} \ll 2^{{{tgt:.1f}}}$) | "
                    "Same $L_p[1/2]$ class as R1, zero clock-unrolling!"
                )
            ax.text(2.4, i, lbl, va="center", ha="left", fontsize=8.2, fontweight="bold", color="#15803d")
        else:
            fl_delta = max(2.0, r["dual_floor_log2"] - tgt)
            ax.barh(i, max(fl_delta, act_delta), height=0.63, color=col, alpha=0.22, zorder=2)
            ax.barh(i, fl_delta, height=0.63, color=col, alpha=0.89, zorder=3)

            right_tip = max(fl_delta, act_delta)
            bname = r["bound_name"]
            if r["id"] == "H1":
                txt = rf"✗ RED ($\mathcal{{D}} = +256.0$b $\mathbb{{Z}}$-lift; Global Floor $\geq 2^{{256}}$) | {bname}"
            else:
                fl_plus = r["dual_floor_log2"] - tgt
                txt = rf"✗ RED ($\mathcal{{D}} = +{fl_plus:.1f}$b floor; Actual +{act_delta:.0f}b) | {bname}"
            ax.text(right_tip * 1.09 + 2.4, i, txt, va="center", ha="left", fontsize=8.0, fontweight="bold", color=col)

    ax.axvspan(-150, 0, color="#dcfce7", alpha=0.45, zorder=1)
    ax.axvline(0.0, color="#111827", linewidth=2.1, zorder=5)

    # Bottom-to-top: C3,C2,C1 [0..2] | H3..H1 [3..5] | R5..R1 [6..10] | R8..R7 [11..12] | G4/R6..G1 [13..16]
    for div_y in (2.5, 5.5, 10.5, 12.5):
        ax.axhline(div_y, color="#9ca3af", linestyle="--", linewidth=0.9, zorder=2)

    y_labels = [pretty_math_name(r["id"], r["name"], r["anchor_scale"]) for r in ordered]
    ax.set_yticks(y_pos)
    ax.set_yticklabels(y_labels, fontsize=8.8)
    ax.set_xlim(-95, 3.5e14)
    ax.set_ylim(-0.75, len(ordered) - 0.15)
    ax.set_xticks([-75, -25, 0, 25, 100, 1000, 10000])
    ax.set_xticklabels(["-75b", "-25b", "0\n(Target Gate)", "+25b", "+100b", "+10³b", "+10⁴b"])

    ax.set_xlabel(r"Galactic Discriminant $\mathcal{D}(n_0) = \log_2(\mathrm{Paradigm\ Floor\ or\ Cost}) - \log_2(\mathrm{Real\text{-}World\ Baseline})$ [Symlog Bit Axis]")
    ax.set_title(r"The Galactic Discriminant $\mathcal{D}(n_0)$ Across 19 Benchmarks: Instant Triage of Mirages vs. Real Wins", pad=54)
    ax.grid(axis="x", linestyle=":", alpha=0.5, zorder=0)

    legend_handles = [
        Patch(facecolor="#16a34a", alpha=0.92, label=r"GREEN ($\mathcal{D} < 0$): Non-Galactic Wins (C1 AlphaEvolve $4\times 4$, C2 Native $L_p[1/2]$, C3 Botrel $\mathbb{F}_p$ Orbit-Batch)"),
        Patch(facecolor="#b91c1c", alpha=0.89, label=r"RED ($\mathcal{D} > 0$): 2026 AI & ECDLP Wave (G1–G3, Zhang G4a, Kiltz G4b, Miller G4c) + Curves (R7–R8)"),
        Patch(facecolor="#2563eb", alpha=0.89, label=r"RED ($\mathcal{D} > 0$): Unrolled-Clock CS, Fibonacci, Chaos & LFSR Classics (R1–R5)"),
        Patch(facecolor="#7c3aed", alpha=0.89, label=r"RED ($\mathcal{D} > 0$): Non-Group Walls (H1 Shannon, H2 Knapsack, H3 CSIDH)"),
        Patch(facecolor="#dc2626", alpha=0.22, label="Shaded Tail: Extra Gap Above Proven Discriminant Floor"),
    ]
    ax.legend(handles=legend_handles, bbox_to_anchor=(0.47, 1.006), loc="lower center", ncol=2, fontsize=7.6, framealpha=0.96)

    plt.tight_layout()
    png_out = os.path.join(FIG_DIR, "fig_pipeline2_18_benchmark_dual_audit.png")
    pdf_out = os.path.join(FIG_DIR, "fig_pipeline2_18_benchmark_dual_audit.pdf")
    fig.savefig(png_out, dpi=240)
    fig.savefig(pdf_out)
    print(f"[PASS] Saved Figure 4:\n  PNG: {png_out}\n  PDF: {pdf_out}")


if __name__ == "__main__":
    main()
