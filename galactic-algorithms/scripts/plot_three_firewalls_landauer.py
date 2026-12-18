#!/usr/bin/env python3
"""
Generates Figure 5 for Section 5 of the Paper:
  `ai_galactic_algorithms/figures/fig_three_firewalls_landauer_von_neumann.pdf` (and `.png`)

Two-Panel Synthesis:
  (a) 100-Year Philosophical & Mathematical Relay (1926 -> 1931/1956 -> 2026):
      Architectural block diagram of the Three Historical Firewalls (Hilbert Pure Syntax ->
      Brouwer/Big-O Weightless Time -> The Galactic Discriminant grounded in von Neumann & Landauer).
  (b) Physical Instantiation in Von Neumann (Space/RAM) x Landauer–Lloyd (Energy/Time) Phase Space:
      Quantitative 2D physical verification of the Galactic Discriminant D(n_0) across C1-C3,
      G4a-G4c, R1-R8, and G2 against Solar/Cosmic Landauer limits, Seth Lloyd's reversible
      Big-Bang quantum limit, and von Neumann's 3D atomic/silicon memory bottleneck.
"""
from __future__ import annotations
import os
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Rectangle

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
FIG_DIR = os.path.abspath(os.path.join(HERE, "..", "figures"))

from galactic_discriminant import (
    LOG2_LLOYD_COSMIC_QUANTUM_OPS,
    LOG2_SUN_LANDAUER_CMB_BITS,
    LOG2_UNIV_LANDAUER_CMB_BITS,
)


def draw_rounded_box(
    ax, x: float, y: float, w: float, h: float, fc: str, ec: str, lw: float = 1.6, pad: float = 0.10
) -> None:
    box = FancyBboxPatch(
        (x + pad, y + pad), w - 2 * pad, h - 2 * pad,
        boxstyle=f"round,pad={pad},rounding_size=0.16",
        facecolor=fc, edgecolor=ec, linewidth=lw, zorder=2,
    )
    ax.add_patch(box)


def draw_down_arrow(ax, x: float, y_top: float, y_bot: float, color: str = "#b91c1c") -> None:
    arr = FancyArrowPatch(
        (x, y_top), (x, y_bot),
        arrowstyle="-|>,head_length=6.0,head_width=3.8",
        linewidth=2.0, color=color, zorder=4,
    )
    ax.add_patch(arr)


def main() -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.8,
        "axes.titlesize": 11.4,
        "axes.titleweight": "bold",
        "axes.labelsize": 10.2,
    })

    fig, (ax_a, ax_b) = plt.subplots(
        2, 1, figsize=(10.0, 9.4), gridspec_kw={"height_ratios": [0.94, 1.08]}
    )
    fig.subplots_adjust(left=0.092, right=0.985, bottom=0.065, top=0.960, hspace=0.20)
    fig.patch.set_facecolor("white")

    # ==========================================================================
    # PANEL (a): The 100-Year Human Relay From Paper Infinity to Physical Reality
    # ==========================================================================
    ax_a.set_xlim(0.0, 10.0)
    ax_a.set_ylim(0.0, 10.0)
    ax_a.axis("off")
    ax_a.set_title('(a) The 100-Year Relay: From Paper Infinity to "Information Is Physical"', pad=6)

    # Stage 1: Hilbert (1925-1926)
    draw_rounded_box(ax_a, 0.08, 8.38, 9.84, 1.46, fc="#f8fafc", ec="#475569", lw=1.6)
    ax_a.text(
        5.0, 9.38, "1925–1926 · David Hilbert (Münster): Pure Paper Syntax",
        ha="center", va="center", fontsize=10.4, fontweight="bold", color="#0f172a", zorder=5,
    )
    ax_a.text(
        5.0, 8.80,
        'Wager: Borrow infinity as tax-free ink on paper; non-contradictory rules cannot lie.',
        ha="center", va="center", fontsize=9.2, color="#334155", zorder=5,
    )

    # Relay 1 -> 2: Brouwer (1928 Vienna) -> Gödel (1931)
    draw_down_arrow(ax_a, 0.60, 8.38, 7.36, color="#b91c1c")
    ax_a.text(
        0.92, 7.88,
        "1928 Vienna (Brouwer) → 1931 Kurt Gödel Shatters the Wager: Chinese Remainder trick packs multi-step\n"
        "   history into one giant integer; short detours through infinity explode back in the finite world.",
        ha="left", va="center", fontsize=8.85, fontweight="bold", color="#991b1b", linespacing=1.22, zorder=5,
    )

    # Stage 2: Brouwer's Finite Steps + Big-O's Back-Door Infinity
    draw_rounded_box(ax_a, 0.08, 5.82, 9.84, 1.50, fc="#eff6ff", ec="#2563eb", lw=1.6)
    ax_a.text(
        5.0, 6.86, "1912–2025 · Brouwer's Finite Steps + Big-O's Back-Door Infinity",
        ha="center", va="center", fontsize=10.3, fontweight="bold", color="#1e3a8a", zorder=5,
    )
    ax_a.text(
        5.0, 6.26,
        "Brouwer allows 2^540 steps; Big-O polices growth via n → ∞ (sneaking Hilbert's ∞ back in!).",
        ha="center", va="center", fontsize=9.1, color="#1e40af", zorder=5,
    )

    # Relay 2 -> 3: 2026 Double Twist + 1930/1956 Baton to von Neumann & Landauer
    draw_down_arrow(ax_a, 0.60, 5.82, 4.14, color="#b91c1c")
    ax_a.text(
        0.92, 5.33,
        "2026 Double Twist — Lean 4 + Big-O's n → ∞ Back Door:\n"
        "   Even 100% constructive code (R1–R4) stuffs Gödel's CRT bill inside o(1)!",
        ha="left", va="center", fontsize=8.95, fontweight="bold", color="#991b1b", zorder=5,
    )
    draw_rounded_box(ax_a, 0.90, 4.22, 8.98, 0.60, fc="#fefce8", ec="#ca8a04", lw=1.25, pad=0.05)
    ax_a.text(
        5.39, 4.52,
        "1930 Königsberg → Mar. 20, 1956: Gödel to Dying von Neumann (kn or kn² with modest k)",
        ha="center", va="center", fontsize=8.95, fontweight="bold", color="#854d0e", zorder=5,
    )

    # Stage 3: Von Neumann, Landauer & D(n0) Conservation Floor
    draw_rounded_box(ax_a, 0.08, 0.14, 9.84, 3.96, fc="#f0fdf4", ec="#15803d", lw=2.0)
    ax_a.text(
        5.0, 3.74,
        '1945–1991 → 2026 · Von Neumann, Landauer & D(n₀): Conservation Floor',
        ha="center", va="center", fontsize=10.3, fontweight="bold", color="#14532d", zorder=5,
    )

    # Left Pillar: Universal Quantum Speed + Irreversible Heat (Lloyd & Landauer)
    draw_rounded_box(ax_a, 0.26, 0.32, 4.64, 3.10, fc="#ffffff", ec="#dc2626", lw=1.35, pad=0.08)
    ax_a.text(
        2.58, 3.19, "1. Reversible Quantum & 2. Heat",
        ha="center", va="center", fontsize=9.3, fontweight="bold", color="#991b1b", zorder=5,
    )
    ax_a.text(
        0.44, 1.58,
        "• Quantum speed (even 0-heat Bennett):\n"
        r"  Earth sunlight 1 yr (Type-I) $\leq 2^{219.3}$" "\n"
        r"  Dyson sphere 1 yr (Type-II) $\leq 2^{250.4}$" "\n"
        r"  Observable Cosmos (Lloyd) $\leq 2^{398.6\text{–}403.8}$" "\n"
        "• Irreversible CMOS heat (Landauer):\n"
        r"  C2 = 1 bite apple; 1 Sun $\leq 2^{232.0}$" "\n"
        r"$\Rightarrow$ Blocks G2–G4c & R1–R8 at 0% bloat",
        ha="left", va="center", fontsize=8.0, color="#1f2937", linespacing=1.16, zorder=5,
    )

    # Right Pillar: 3D Atomic Matter Limit (von Neumann)
    draw_rounded_box(ax_a, 5.10, 0.32, 4.64, 3.10, fc="#ffffff", ec="#1d4ed8", lw=1.35, pad=0.08)
    ax_a.text(
        7.42, 3.19, "3. 3D Atomic Matter (von Neumann)",
        ha="center", va="center", fontsize=9.3, fontweight="bold", color="#1e3a8a", zorder=5,
    )
    ax_a.text(
        5.28, 1.62,
        "• Stored bits occupy real 3D atoms\n"
        "• Enforces physical hardware RAM limit\n"
        "• C3 needs modest energy (1.94 GWh),\n"
        "  but 10.4 billion tons of 3D-NAND Si\n"
        "  (20.9 tons even @ 1 silicon atom/bit!)\n"
        r"$\Rightarrow$ Separates Matter Wall from Mirages",
        ha="left", va="center", fontsize=8.25, color="#1f2937", linespacing=1.22, zorder=5,
    )

    # ==========================================================================
    # PANEL (b): When Physical Nature Audits All 19 Benchmarks
    # ==========================================================================
    ax_b.set_title("(b) When Physics Audits the Bill: 3D Silicon Matter vs. Heat & Quantum Cost", pad=6)
    ax_b.set_xlim(0.0, 800.0)
    ax_b.set_ylim(0.0, 115.0)

    # Shaded physical regimes
    ax_b.add_patch(Rectangle((0.0, 0.0), 144.0, 60.0, facecolor="#dcfce7", edgecolor="none", alpha=0.65, zorder=1))
    ax_b.add_patch(Rectangle((0.0, 60.0), 148.0, 55.0, facecolor="#dbeafe", edgecolor="none", alpha=0.45, zorder=1))
    ax_b.add_patch(Rectangle((219.3, 0.0), 580.7, 115.0, facecolor="#fee2e2", edgecolor="none", alpha=0.38, zorder=1))

    # Vertical Reversible Quantum Dynamics (Margolus-Levitin / Lloyd) Thresholds
    ax_b.axvline(144.0, color="#111827", linestyle="--", linewidth=1.4, zorder=2)
    ax_b.text(149.0, 35.5, "256b Baseline\n(Pollard ρ: $2^{144}$)", rotation=90, ha="left", va="center", fontsize=8.6, fontweight="bold", color="#111827")

    ax_b.axvline(219.30, color="#d97706", linestyle="-.", linewidth=1.55, zorder=2)
    ax_b.text(215.2, 74.0, r"Earth Sunlight 1 yr ML ($2^{219.3}$)", rotation=90, ha="right", va="center", fontsize=8.5, fontweight="bold", color="#b45309")

    ax_b.axvline(250.35, color="#dc2626", linestyle="-.", linewidth=1.65, zorder=2)
    ax_b.text(255.8, 74.0, r"Dyson Sphere 1 yr ML ($2^{250.4}$)", rotation=90, ha="left", va="center", fontsize=8.5, fontweight="bold", color="#b91c1c")

    ax_b.axvline(LOG2_LLOYD_COSMIC_QUANTUM_OPS, color="#7f1d1d", linestyle="-", linewidth=1.85, zorder=2)
    ax_b.text(LOG2_LLOYD_COSMIC_QUANTUM_OPS + 6.0, 74.0, "Lloyd Quantum Cosmos ($2^{403.8}$)", rotation=90, ha="left", va="center", fontsize=8.6, fontweight="bold", color="#7f1d1d")

    # Horizontal Von Neumann Spatial Memory Thresholds
    ax_b.axhline(60.0, color="#1d4ed8", linestyle="--", linewidth=1.35, zorder=2)
    ax_b.text(6.0, 61.6, r"1 EiB Cap ($2^{60}\,$B)", ha="left", va="bottom", fontsize=8.6, fontweight="bold", color="#1d4ed8")

    ax_b.axhline(95.5, color="#1e3a8a", linestyle=":", linewidth=1.3, zorder=2)
    ax_b.text(435.0, 96.8, r"$2^{95.5}\,$B = 10.4B-t 3D-NAND / 20.9t @ 1 Si-atom/bit", ha="left", va="bottom", fontsize=8.5, color="#1e3a8a")

    # Zone Banner Labels
    ax_b.text(72.0, 3.6, "EARTH-FEASIBLE\nGREEN ZONE", ha="center", va="center", fontsize=8.3, fontweight="bold", color="#15803d")

    # Positive Controls (C1, C2, C3) at exact Table 5 RAM coordinates (y = 10.0, 36.0, 95.5)
    ax_b.scatter([5.58], [10.0], s=84, color="#16a34a", edgecolor="#052e16", linewidth=1.1, zorder=5)
    ax_b.text(14.5, 14.5, "C1 (4×4 MatMul,\n48 mults, 1 KiB)", va="center", fontsize=8.2, fontweight="bold", color="#15803d")

    ax_b.scatter([82.35], [36.0], s=88, color="#16a34a", edgecolor="#052e16", linewidth=1.1, zorder=5)
    ax_b.text(6.0, 42.5, "C2 (Native $\\mathbb{F}_p$ IC)\n17.7 kJ (1 bite!)", fontsize=8.4, fontweight="bold", color="#15803d")

    # C3 (Botrel Orbit-Batch) + Memory-Cap Rebound Arrow at 1 EiB
    ax_b.scatter([117.69], [95.5], s=140, marker="*", color="#0284c7", edgecolor="#0c4a6e", linewidth=1.1, zorder=6)
    ax_b.text(8.0, 102.5, "C3 (Botrel $\\mathbb{F}_p$ Orbit-Batch)\n$2^{117.7}$ ops (1.94 GWh @2.7K),\nblocked by 3D Silicon Mass!", fontsize=8.6, fontweight="bold", color="#0369a1")
    ax_b.scatter([185.39], [60.0], s=62, marker="s", color="#0284c7", edgecolor="#0c4a6e", zorder=5)
    reb = FancyArrowPatch(
        (119.0, 93.5), (183.0, 62.0),
        connectionstyle="arc3,rad=0.18",
        arrowstyle="-|>,head_length=5.8,head_width=3.6",
        linewidth=1.6, linestyle="--", color="#0369a1", zorder=5,
    )
    ax_b.add_patch(reb)
    ax_b.text(6.0, 74.5, "At 1 EiB RAM cap:\nrebounds → $2^{185.4}$", fontsize=8.4, color="#0369a1", fontweight="bold")

    # Galactic Benchmarks: ALL sit at true Table 5 RAM coordinates (y <= 35.0, strictly <= stated RAM ceilings!)
    # 0%-Fat Floor (circle) ---> Tightest Concrete Cost (diamond)
    pill = {"boxstyle": "round,pad=0.14", "facecolor": "white", "edgecolor": "none", "alpha": 0.90}
    gal_rows = [
        # (floor_x, actual_x, true_ram_y, label, (lbl_x, lbl_y), vertical_leader_x_or_None)
        (231.23, 400.82, 16.0, "R1–R5 (Graph/Fib/Chaos): $2^{231–233}$ → $2^{401–404}$ (>3,900× Type-I)", (234.0, 5.5), 231.23),
        (227.97, 619.00, 19.8, "G4c (Miller GLV): $2^{228.0}$ → $2^{619}$ (>10²× Type-I)", (458.0, 12.6), 555.0),
        (377.90, 540.83, 24.0, "G4b (Kiltz): $2^{377.9}$ → $2^{540.8}$ (>10³⁸× Dyson!)", (552.0, 22.8), None),
        (346.07, 896.20, 28.0, "G4a (Zhang 1-Stg.): $2^{346.1}$ → $2^{896}$ (>10²⁸× Dyson!)", (315.0, 38.8), 346.07),
        (544.24, 738.43, 32.0, "R7 (Genus-2): $2^{544.2}$ → $2^{738.4}$ (>Lloyd Cosmos!)", (442.0, 46.6), 544.24),
        (688.20, 946.01, 35.0, "R8 (Genus-3): $2^{688.2}$ → $2^{946}$ (>10⁸⁵× Lloyd)", (498.0, 54.4), 688.20),
    ]
    for fx, ax_x, yy, lbl, (lx, ly), vlead_x in gal_rows:
        ax_b.scatter([fx], [yy], s=58, marker="o", color="#dc2626", edgecolor="#450a0a", linewidth=0.95, zorder=6)
        capped_ax = min(ax_x, 784.0)
        if ax_x <= 784.0:
            ax_b.scatter([capped_ax], [yy], s=52, marker="D", color="#fca5a5", edgecolor="#991b1b", linewidth=1.05, zorder=5)
        arr = FancyArrowPatch(
            (fx + 4.5, yy), (capped_ax - (4.5 if ax_x <= 784.0 else 0.0), yy),
            arrowstyle="-|>,head_length=4.6,head_width=2.9",
            linewidth=1.25, color="#dc2626", alpha=0.85, zorder=4,
        )
        ax_b.add_patch(arr)
        ax_b.text(lx, ly, lbl, fontsize=8.3, fontweight="bold", color="#7f1d1d", bbox=pill, zorder=7)
        if vlead_x is not None:
            y_start = ly + 2.3 if ly < yy else ly - 0.5
            y_end = yy - 0.8 if ly < yy else yy + 0.9
            ax_b.plot([vlead_x, vlead_x], [y_start, y_end], color="#b91c1c", lw=0.85, ls=":", alpha=0.85, zorder=5)

    # Off-chart G2 callout box at top-right
    ax_b.text(
        475.0, 106.5,
        r"G2 (Cogentic Factoring): $2^{6,382}$ ($\gg$ chart!)",
        fontsize=8.8, fontweight="bold", color="#991b1b",
        bbox={"boxstyle": "round,pad=0.26", "facecolor": "#fef2f2", "edgecolor": "#dc2626", "linewidth": 1.1},
    )

    # Legend key inside panel (b)
    ax_b.scatter([455.0], [74.0], s=54, marker="o", color="#dc2626", edgecolor="#450a0a", zorder=6)
    ax_b.text(468.0, 74.0, "0%-Bloat Physical Floor", va="center", fontsize=8.8, fontweight="bold", color="#7f1d1d")
    ax_b.scatter([455.0], [67.8], s=50, marker="D", color="#fca5a5", edgecolor="#991b1b", zorder=6)
    ax_b.text(468.0, 67.8, "Tightest Concrete Cost", va="center", fontsize=8.8, color="#991b1b")

    ax_b.set_xlabel(r"Reversible Quantum Action & Physical Ops: $\log_2(\mathrm{Operations\ at\ Real\text{-}World\ Scale\ } n_0)$")
    ax_b.set_ylabel(r"3D Physical Memory Matter: $\log_2(\mathrm{Peak\ RAM\ Bytes})$")
    ax_b.set_xticks([0, 144, 219, 250, 404, 541, 688])
    ax_b.set_xticklabels(["0", "144\n(ρ)", "219", "250", "404\n(Lloyd)", "541", "688"])
    ax_b.set_yticks([0, 24, 40, 60, 80, 95.5])
    ax_b.set_yticklabels(["1 B", "16 MiB", "1 TiB", "1 EiB", "$2^{80}$ B", "$2^{95.5}$ B"])
    ax_b.grid(True, linestyle=":", alpha=0.45, zorder=0)

    png_out = os.path.join(FIG_DIR, "fig_three_firewalls_landauer_von_neumann.png")
    pdf_out = os.path.join(FIG_DIR, "fig_three_firewalls_landauer_von_neumann.pdf")
    fig.savefig(png_out, dpi=240)
    fig.savefig(pdf_out)
    print(f"[PASS] Saved Figure 5:\n  PNG: {png_out}\n  PDF: {pdf_out}")


if __name__ == "__main__":
    main()
