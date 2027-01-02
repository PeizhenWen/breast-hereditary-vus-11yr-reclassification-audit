#!/usr/bin/env python3
"""
Publication-grade final Figure Generator for 10-Gene Hereditary Breast Cancer VUS Audit.
Produces vector PDFs (170.0 mm width, pdf.fonttype=42, 0 Type 3 fonts) and 300-DPI PNGs in
`_WORK/figures/`:
  Main Figures:
    - Figure_1 : First-Exit Competing-Risk Trajectories (with Jun 2023 wave-robust CIF & conflict polarity)
                 & 10-Yr Ever-Definitive Resolution by Gene (exact 1-decimal upgrade shares)
    - Figure_2 : Spike-Excluded Recorded Evaluation Activity, Exploratory Staggered DiD (Primary All-Month
                 vs Clean vs Updated MAVE with Exact Rademacher WCB P), & Clean-Panel Controlled ITS
    - Figure_3 : Cross-Ancestry gnomAD final Burden, Bidirectional Variant-Level Popmax Reclassification
                 Disparity (LB/B sHR vs LP/P sHR), & 399 BA1/BS1 Review Candidates (incl. Strict Subset)
  Supplementary Figures (strictly sequential S1-S4):
    - Figure_S1 : 11-Year Growth (2015-2026) & December 2026 Classification Composition / 3-Star Coverage
    - Figure_S2 : RAD51D Readthrough Audit (Static TSV Jun 2017 Patch vs Persistent Live 2026 E-utilities Trap)
                  & Multiverse First-Exit Sensitivity
    - Figure_S3 : Retrospective 3-Star Expert-Panel Benchmarking (ENIGMA & ClinGen eRepo) & ACMG Evidence Codes
    - Figure_S4 : Candidate Laboratory Re-Query Risk Map & BA1/BS1 Review Queue / CIViC Density
"""
from __future__ import annotations

import json
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.gridspec as gridspec
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
from mpl_toolkits.axes_grid1.inset_locator import inset_axes, mark_inset
import numpy as np
import pandas as pd

BASE_DIR = Path(__file__).resolve().parents[2]
RES_DIR = BASE_DIR / "_WORK" / "03_results"
R_IN_DIR = RES_DIR / "r_inputs"
OUT_DIR = BASE_DIR / "_WORK" / "figures"
OUT_DIR.mkdir(parents=True, exist_ok=True)

DATA = json.loads((RES_DIR / "master_results.json").read_text(encoding="utf-8"))
AUDIT = json.loads((RES_DIR / "comprehensive_sensitivity_and_polarity_audit.json").read_text(encoding="utf-8"))

UNROUNDED_ED_10YR = {
    "BRCA1":  (4.538799, 10.070940),
    "BRCA2":  (1.797214,  8.032925),
    "PALB2":  (0.999408,  3.552597),
    "TP53":   (12.755524, 11.808781),
    "CDH1":   (1.074377, 15.896965),
    "CHEK2":  (1.833601,  1.697842),
    "ATM":    (1.760571,  2.986529),
    "RAD51C": (1.710547,  8.857186),
    "RAD51D": (0.515710,  3.611384),
    "BARD1":  (0.487637,  3.134701),
}

UNROUNDED_FE_PEN_10YR = {
    "High":     {"conf": 64.8181, "lbb": 5.8959, "lpp": 0.9712},
    "Moderate": {"conf": 31.6572, "lbb": 2.3085, "lpp": 0.5458},
}

UNROUNDED_MULTIVERSE = [
    ("Primary\nAll VUS",               2.6409, 4.5386, 0.8034),
    ("Incident Only\n(T0 ≥ Jun 2015)", 2.4961, 3.7241, 0.7404),
    ("Ever ≥2-Star\nReview",           1.6619, 2.2701, 0.6498),
    ("Missense\nOnly",                 1.4151, 3.1500, 0.4946),
]

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Times New Roman", "DejaVu Serif"],
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "axes.edgecolor": "#111111",
    "axes.linewidth": 0.75,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "xtick.labelsize": 6.4,
    "ytick.labelsize": 6.4,
    "axes.labelsize": 7.0,
    "axes.titlesize": 7.3,
    "legend.fontsize": 6.1,
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "axes.unicode_minus": True,
})

W_MM = 170.0
W_IN = W_MM / 25.4

C_BLUE = "#0072B2"
C_VERM = "#D55E00"
C_AMBER = "#E69F00"
C_TEAL = "#009E73"
C_SKY = "#56B4E9"
C_PURPLE = "#CC79A7"
C_SLATE = "#607080"
C_DARK = "#1E293B"
C_RED = "#B91C1C"

GENES_10 = ["BRCA1", "BRCA2", "PALB2", "TP53", "CDH1", "CHEK2", "ATM", "RAD51C", "RAD51D", "BARD1"]
HIGH_PEN = {"BRCA1", "BRCA2", "PALB2", "TP53", "CDH1"}


def rhu(val: float, nd: int = 1) -> str:
    q = Decimal("1") if nd == 0 else Decimal("10") ** (-nd)
    return str(Decimal(str(val)).quantize(q, rounding=ROUND_HALF_UP))


def fmt_signed(val: float, nd: int = 2) -> str:
    s = rhu(abs(val), nd)
    if val < 0 and float(s) != 0.0:
        return f"\u2212{s}"
    return f"+{s}"


def fmt_p(p: float | None) -> str:
    if p is None or not np.isfinite(p):
        return "P=NA"
    if p < 0.001:
        return "P<0.001"
    return f"P={rhu(p, 3)}"


def save_both(fig: plt.Figure, name: str) -> None:
    pdf_p = OUT_DIR / f"{name}.pdf"
    png_p = OUT_DIR / f"{name}.png"
    fig.savefig(pdf_p, format="pdf")
    fig.savefig(png_p, format="png", dpi=300)
    plt.close(fig)
    print(f"  [FIG final] Saved {name}.pdf & {name}.png", flush=True)


# =============================================================================
# MAIN FIGURE 1: Competing-Risk Multi-State Trajectories & 10-Yr Gene Profile
# =============================================================================
def make_main_figure_1() -> None:
    fig = plt.figure(figsize=(W_IN, 132.0 / 25.4))
    gs = gridspec.GridSpec(
        1, 2, width_ratios=[1.12, 1.20],
        left=0.085, right=0.98, top=0.77, bottom=0.125, wspace=0.28
    )

    rm = DATA["r_mstate_and_its"]
    hp = rm["by_penetrance_aj"]["High"]
    mp = rm["by_penetrance_aj"]["Moderate"]
    w1_c10 = AUDIT["r_v51"]["wave_robust_and_table1"]["w1_excl_jun23_wave"]["overall"]["yr_10"]["Conf"]
    pol_sc = AUDIT["conflict_polarity_disaggregation"]["first_exit_still_conf_11435"]

    axA = fig.add_subplot(gs[0, 0])
    xh = [r["yr"] for r in hp["curve"]]
    xm = [r["yr"] for r in mp["curve"]]

    axA.axvline(10.0, color="#666666", linestyle=":", lw=0.85, zorder=1)
    axA.fill_between(xh, [r["lbb_lo"] for r in hp["curve"]], [r["lbb_hi"] for r in hp["curve"]], color=C_BLUE, alpha=0.12, step="post")
    axA.plot(xh, [r["lbb_pct"] for r in hp["curve"]], color=C_BLUE, lw=1.7, drawstyle="steps-post", label="High-Pen: LB/B Downgrade")
    axA.plot(xm, [r["lbb_pct"] for r in mp["curve"]], color=C_BLUE, lw=1.45, linestyle="--", drawstyle="steps-post", label="Mod-Pen: LB/B Downgrade")

    axA.plot(xh, [r["conf_pct"] for r in hp["curve"]], color=C_AMBER, lw=1.6, drawstyle="steps-post", label="High-Pen: Conflicting")
    axA.plot(xm, [r["conf_pct"] for r in mp["curve"]], color=C_AMBER, lw=1.4, linestyle="--", drawstyle="steps-post", label="Mod-Pen: Conflicting")

    axA.fill_between(xh, [r["lpp_lo"] for r in hp["curve"]], [r["lpp_hi"] for r in hp["curve"]], color=C_VERM, alpha=0.14, step="post")
    axA.plot(xh, [r["lpp_pct"] for r in hp["curve"]], color=C_VERM, lw=1.7, drawstyle="steps-post", label="High-Pen: LP/P Upgrade")
    axA.plot(xm, [r["lpp_pct"] for r in mp["curve"]], color=C_VERM, lw=1.45, linestyle="--", drawstyle="steps-post", label="Mod-Pen: LP/P Upgrade")

    ymax_a = 104.0
    axA.set_xlim(0, 11.2)
    axA.set_xticks([0, 1, 3, 5, 7, 10])
    axA.set_ylim(0, ymax_a)
    axA.set_xlabel("Years From First Observed VUS (T0)")
    axA.set_ylabel("Aalen–Johansen Cumulative Incidence (%)")
    axA.set_title("A. First-Exit Competing-Risk VUS Trajectories", loc="left", fontweight="bold", pad=46, fontsize=7.1)
    axA.legend(loc="lower center", ncol=2, frameon=True, facecolor="#FFFFFF", edgecolor="#CCCCCC", fontsize=5.9, bbox_to_anchor=(0.49, 1.02))
    axA.text(10.15, 73.0, "10-yr\nhorizon", ha="left", va="bottom", fontsize=5.3, color="#555555")

    hp10 = UNROUNDED_FE_PEN_10YR["High"]
    mp10 = UNROUNDED_FE_PEN_10YR["Moderate"]
    axA.text(
        0.025, 0.98,
        f"10-Yr High-Pen: Conf {rhu(hp10['conf'],1)}%, LB/B {rhu(hp10['lbb'],1)}%, LP/P {rhu(hp10['lpp'],1)}%\n"
        f"10-Yr Mod-Pen:  Conf {rhu(mp10['conf'],1)}%, LB/B {rhu(mp10['lbb'],1)}%, LP/P {rhu(mp10['lpp'],1)}%\n"
        f"Excl. Jun 2023 wave: 10-Yr Conf {rhu(w1_c10['cif_pct'],1)}% ({rhu(w1_c10['ci_low_pct'],1)}–{rhu(w1_c10['ci_high_pct'],1)}%)\n"
        f"Still conflicting (11,435/12,277; 93.1%): {rhu(pol_sc['benign_lag_pct'],1)}% LB/B vs VUS,\n"
        f"{rhu(pol_sc['actionable_any_LPP_pct'],1)}% (n={pol_sc['actionable_any_LPP']}) LP/P-involving | At risk 5y/10y: 19,379/2,823",
        transform=axA.transAxes, ha="left", va="top", fontsize=5.05,
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#F4F7FA", edgecolor="#778899", lw=0.55),
    )

    # Low-incidence zoomed inset (0-7.2%) placed cleanly below the callout box
    axins = inset_axes(axA, width="43%", height="27%", loc="upper left", bbox_to_anchor=(0.075, -0.30, 0.92, 0.96), bbox_transform=axA.transAxes)
    axins.set_facecolor("#FFFFFF")
    axins.axvline(10.0, color="#888888", linestyle=":", lw=0.65)
    axins.fill_between(xh, [r["lbb_lo"] for r in hp["curve"]], [r["lbb_hi"] for r in hp["curve"]], color=C_BLUE, alpha=0.14, step="post")
    axins.plot(xh, [r["lbb_pct"] for r in hp["curve"]], color=C_BLUE, lw=1.25, drawstyle="steps-post")
    axins.plot(xm, [r["lbb_pct"] for r in mp["curve"]], color=C_BLUE, lw=1.05, linestyle="--", drawstyle="steps-post")
    axins.fill_between(xh, [r["lpp_lo"] for r in hp["curve"]], [r["lpp_hi"] for r in hp["curve"]], color=C_VERM, alpha=0.16, step="post")
    axins.plot(xh, [r["lpp_pct"] for r in hp["curve"]], color=C_VERM, lw=1.25, drawstyle="steps-post")
    axins.plot(xm, [r["lpp_pct"] for r in mp["curve"]], color=C_VERM, lw=1.05, linestyle="--", drawstyle="steps-post")
    axins.set_xlim(0, 11.0)
    axins.set_ylim(0, 7.2)
    axins.set_xticks([0, 5, 10])
    axins.set_yticks([0, 2, 4, 6])
    axins.tick_params(labelsize=5.1, length=2.0, pad=1.2)
    for sp in ("top", "right", "bottom", "left"):
        axins.spines[sp].set_visible(True)
        axins.spines[sp].set_color("#555555")
        axins.spines[sp].set_linewidth(0.55)
    axins.set_title("Direct Definitive Exits (0–7%)", fontsize=5.3, fontweight="bold", pad=2, color="#222222")

    # Panel B: Gene-Specific 10-Yr Ever-Definitive CIF (EXACT 1-decimal upgrade shares matching Table 1!)
    axB = fig.add_subplot(gs[0, 1])
    yb = np.arange(len(GENES_10))[::-1]
    lpp10 = [UNROUNDED_ED_10YR[g][0] for g in GENES_10]
    lbb10 = [UNROUNDED_ED_10YR[g][1] for g in GENES_10]
    ushare = [lpp10[i] / (lpp10[i] + lbb10[i]) * 100.0 for i in range(len(GENES_10))]

    h = 0.34
    axB.barh(yb + h / 2, lbb10, height=h, color=C_BLUE, edgecolor="#222222", lw=0.35, label="10-Yr Ever-Definitive LB/B Downgrade (%)")
    axB.barh(yb - h / 2, lpp10, height=h, color=C_VERM, edgecolor="#222222", lw=0.35, label="10-Yr Ever-Definitive LP/P Upgrade (%)")
    axB.axhline(4.5, color="#666666", linestyle=":", lw=0.9)

    xmax_b = max(lbb10 + lpp10) * 1.80
    for i, g in enumerate(GENES_10):
        y = yb[i]
        m_val = max(lbb10[i], lpp10[i])
        axB.text(
            m_val + xmax_b * 0.018, y,
            f"{rhu(lpp10[i], 1)}% / {rhu(lbb10[i], 1)}% ({rhu(ushare[i], 1)}% up)",
            ha="left", va="center", fontsize=5.85, color="#111111",
        )

    axB.set_yticks(yb)
    axB.set_yticklabels(GENES_10, fontsize=6.3, fontweight="bold")
    axB.set_xlim(0, xmax_b)
    axB.set_xlabel("10-Yr Ever-Definitive CIF (%)  [LP/P / LB/B (% Up)]")
    axB.set_title("B. Ten-Year Ever-Definitive Resolution by Gene", loc="left", fontweight="bold", pad=46, fontsize=7.1)
    axB.legend(loc="lower center", ncol=1, frameon=True, facecolor="#FFFFFF", edgecolor="#CCCCCC", fontsize=6.0, bbox_to_anchor=(0.48, 1.02))

    save_both(fig, "Figure_1")


# =============================================================================
# MAIN FIGURE 2: Exploratory Evaluation Activity, Staggered DiD (+WCB) & Clean ITS
# =============================================================================
def make_main_figure_2() -> None:
    fig = plt.figure(figsize=(W_IN, 138.0 / 25.4))
    gs = gridspec.GridSpec(
        1, 2, width_ratios=[1.02, 1.20],
        left=0.085, right=0.985, top=0.77, bottom=0.125, wspace=0.52
    )

    panel = pd.read_csv(R_IN_DIR / "monthly_gene_resolution_panel.csv")
    sp1 = AUDIT["r_v51"]["policy_did_specs"]["spec1_original"]
    sp2 = AUDIT["r_v51"]["policy_did_specs"]["spec2_updated_mave_print"]
    cits = AUDIT["r_v51"]["its_suite"]["clean_nospike_2ctrl_upd"]["controlled_diff"]

    # Panel A: Spike-Excluded Monthly Recorded Definitive Evaluation Activity
    axA = fig.add_subplot(gs[0, 0])
    p_clean = panel[panel["is_bulk_spike_month"] == 0].copy()
    p_clean["yr_f"] = p_clean["ym"].str[:4].astype(int) + (p_clean["ym"].str[5:7].astype(int) - 1) / 12.0

    def _series(genes_sub: list[str]) -> tuple[np.ndarray, np.ndarray]:
        sub = p_clean[p_clean["gene"].isin(genes_sub)].groupby("yr_f")["res_rate_per_1000_vus_mo"].mean().sort_index()
        sm = sub.rolling(4, min_periods=1, center=True).mean()
        return sm.index.values, sm.values

    x1, y1 = _series(["BRCA1"])
    x2, y2 = _series(["TP53", "CDH1"])
    x3, y3 = _series(["BARD1", "RAD51D"])

    axA.plot(x1, y1, color=C_VERM, lw=1.6, label="BRCA1 (Findlay SGE 2018 + ENIGMA)")
    axA.plot(x2, y2, color=C_BLUE, lw=1.6, label="TP53 / CDH1 (Early VCEP + MAVE)")
    axA.plot(x3, y3, color=C_SLATE, lw=1.5, linestyle="--", label="Uncovered Controls (BARD1/RAD51D)")

    ymax_a = max(np.nanmax(y1), np.nanmax(y2), np.nanmax(y3)) * 1.24
    axA.axvline(2018.83, color="#666666", linestyle=":", lw=0.85)
    axA.text(2018.58, ymax_a * 0.96, "2018\nSGE/CDH1", ha="right", va="top", fontsize=5.6, color="#333333")
    axA.axvline(2021.0, color="#666666", linestyle=":", lw=0.85)
    axA.text(2021.22, ymax_a * 0.96, "2021\nTP53 VCEP", ha="left", va="top", fontsize=5.6, color="#333333")
    axA.axvline(2023.85, color="#666666", linestyle=":", lw=0.85)
    axA.text(2024.10, ymax_a * 0.96, "2023\nENIGMA/v4", ha="left", va="top", fontsize=5.6, color="#333333")

    axA.axvspan(2026.5, 2027.0, color="#E5E7EB", alpha=0.65, zorder=0)
    axA.text(2026.75, ymax_a * 0.96, "Lag", ha="center", va="top", fontsize=5.1, color="#555555")
    axA.set_xlim(2015.0, 2027.2)
    axA.set_xticks([2015, 2017, 2019, 2021, 2023, 2025, 2027])
    axA.set_ylim(0, ymax_a)
    axA.set_xlabel("Calendar Year (Spike-Excluded 4-Month Rolling Mean)")
    axA.set_ylabel("Definitive Variant-Months / 1,000 VUS-Mo")
    axA.set_title("A. Recorded Definitive Evaluation Activity", loc="left", fontweight="bold", pad=46, fontsize=7.0)
    axA.legend(loc="lower center", ncol=1, frameon=True, facecolor="#FFFFFF", edgecolor="#CCCCCC", fontsize=5.85, bbox_to_anchor=(0.49, 1.02))

    # Panel B1: Exploratory Staggered TWFE DiD (Primary All-Month FIRST, then Clean & Updated MAVE, with Exact WCB P)
    gsB = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=gs[0, 1], height_ratios=[1.08, 1.15], hspace=0.55)
    axB1 = fig.add_subplot(gsB[0, 0])
    rows_b1 = [
        ("VCEP (All, Primary)",    sp1["twfe_all"]["vcep"],     C_SLATE),
        ("VCEP (Clean)",           sp1["twfe_nospike"]["vcep"], C_BLUE),
        ("VCEP (Upd. MAVE Clean)", sp2["twfe_nospike"]["vcep"], C_SKY),
        ("MAVE/SGE (All)",         sp1["twfe_all"]["mave"],     C_VERM),
        ("MAVE/SGE (Clean)",       sp1["twfe_nospike"]["mave"], C_AMBER),
        ("MAVE (Upd. Clean)",      sp2["twfe_nospike"]["mave"], C_TEAL),
    ]
    y1_pos = np.arange(len(rows_b1))[::-1]
    axB1.axvline(0.0, color="#555555", linestyle="--", lw=0.85)
    lo1 = min(r["ci_low_df9"] for _, r, _ in rows_b1)
    hi1 = max(r["ci_high_df9"] for _, r, _ in rows_b1)
    sp1_r = max(hi1 - lo1, 2.0)
    for i, (lbl, r, col) in enumerate(rows_b1):
        axB1.plot([r["ci_low_df9"], r["ci_high_df9"]], [y1_pos[i], y1_pos[i]], color=col, lw=1.4)
        axB1.scatter([r["est"]], [y1_pos[i]], color=col, s=20, edgecolors="#111111", lw=0.4, zorder=4)
        pw = f"WCB {fmt_p(r['p_wcb_exact'])}"
        axB1.text(hi1 + 0.06 * sp1_r, y1_pos[i], f"{fmt_signed(r['est'], 2)} ({pw})", ha="left", va="center", fontsize=5.45)
    axB1.set_yticks(y1_pos)
    axB1.set_yticklabels([lbl for lbl, _, _ in rows_b1], fontsize=5.65, fontweight="bold")
    axB1.set_xlim(lo1 - 0.08 * sp1_r, hi1 + 0.92 * sp1_r)
    axB1.set_xlabel("Exploratory TWFE DiD Δ Activity / 1,000 VUS-Mo (df=9 CI)")
    axB1.set_title("B1. Exploratory Staggered DiD (Exact 1,024-Draw WCB)", loc="left", fontweight="bold", pad=6, fontsize=6.7)

    # Panel B2: Clean-Panel (Spike-Excluded) Controlled ITS Slope Contrasts vs Uncovered Controls
    axB2 = fig.add_subplot(gsB[1, 0])
    rows_b2 = [
        ("BRCA1 (2018 SGE)",  cits["BRCA1_SGE2018"],  C_VERM),
        ("CDH1 (2018 VCEP)",  cits["CDH1_VCEP2018"],  C_BLUE),
        ("ATM (2023 VCEP)",   cits["ATM_VCEP2023"],   C_SKY),
        ("TP53 (2021 VCEP)",  cits["TP53_VCEP2021"],  C_TEAL),
        ("PALB2 (2023 VCEP)", cits["PALB2_VCEP2023"], C_AMBER),
        ("BRCA2 (2023 VCEP)", cits["BRCA2_VCEP2023"], C_PURPLE),
    ]
    y2_pos = np.arange(len(rows_b2))[::-1]
    axB2.axvline(0.0, color="#555555", linestyle="--", lw=0.85)
    lo2 = min(r["slope_ci_low"] for _, r, _ in rows_b2)
    hi2 = max(r["slope_ci_high"] for _, r, _ in rows_b2)
    sp2_r = max(hi2 - lo2, 0.2)
    for i, (lbl, r, col) in enumerate(rows_b2):
        axB2.plot([r["slope_ci_low"], r["slope_ci_high"]], [y2_pos[i], y2_pos[i]], color=col, lw=1.4)
        axB2.scatter([r["slope_est"]], [y2_pos[i]], color=col, s=20, edgecolors="#111111", lw=0.4, zorder=4)
        axB2.text(hi2 + 0.06 * sp2_r, y2_pos[i], f"{fmt_signed(r['slope_est'], 2)} ({fmt_p(r['slope_p'])})", ha="left", va="center", fontsize=5.55)
    axB2.set_yticks(y2_pos)
    axB2.set_yticklabels([lbl for lbl, _, _ in rows_b2], fontsize=5.65, fontweight="bold")
    axB2.set_xlim(lo2 - 0.10 * sp2_r, hi2 + 0.72 * sp2_r)
    axB2.set_xlabel("Controlled ITS Δ Slope vs Controls (/1,000 VUS-Mo²)")
    axB2.set_title("B2. Clean-Panel Controlled ITS Contrasts (n = 1,377)", loc="left", fontweight="bold", pad=6, fontsize=6.7)

    save_both(fig, "Figure_2")


# =============================================================================
# MAIN FIGURE 3: Cross-Ancestry Burden, Bidirectional Popmax Hazards & 399 BA1/BS1
# =============================================================================
def make_main_figure_3() -> None:
    fig = plt.figure(figsize=(W_IN, 138.0 / 25.4))
    gs = gridspec.GridSpec(
        1, 2, width_ratios=[1.10, 1.22],
        left=0.085, right=0.985, top=0.80, bottom=0.13, wspace=0.30
    )

    gn = DATA["cross_ancestry_gnomad_v41"]
    ae = gn["ancestry_equity_table"]
    zsum = gn["ba1_bs1_review_summary"]
    fg_ed = DATA["r_mstate_and_its"]["fine_gray_ever_def_ancestry"]
    ba_aud = AUDIT["ba1_bs1_audit"]

    # Panel A: Model-Estimated VUS Carrier Burden
    axA = fig.add_subplot(gs[0, 0])
    anc_order = sorted(["nfe", "eas", "afr", "sas", "amr", "mid", "fin", "asj"],
                       key=lambda a: ae[a]["vus_carrier_per_1000_all10"], reverse=True)
    anc_lbls = {"nfe": "NFE\n(Ref)", "eas": "EAS", "afr": "AFR", "sas": "SAS", "amr": "AMR", "mid": "MID", "fin": "FIN", "asj": "ASJ"}
    xa = np.arange(len(anc_order))
    hi_vals = np.array([ae[a]["vus_carrier_per_1000_high5"] for a in anc_order])
    mo_vals = np.array([ae[a]["vus_carrier_per_1000_mod5"] for a in anc_order])
    tot_vals = np.array([ae[a]["vus_carrier_per_1000_all10"] for a in anc_order])

    axA.bar(xa, hi_vals, width=0.62, color=C_VERM, edgecolor="#222222", lw=0.4, label="High-Penetrance 5 Genes")
    axA.bar(xa, mo_vals, bottom=hi_vals, width=0.62, color=C_BLUE, edgecolor="#222222", lw=0.4, label="Moderate-Penetrance 5 Genes")
    axA.axhline(ae["nfe"]["vus_carrier_per_1000_all10"], color="#444444", linestyle="--", lw=0.85, zorder=2)

    ymax_a = max(tot_vals) * 1.24
    for i, a in enumerate(anc_order):
        rat = ae[a]["ratio_vs_nfe_all10"]
        lbl_top = f"{rhu(tot_vals[i], 0)}\n({rhu(rat, 2)}×)" if a != "nfe" else f"{rhu(tot_vals[i], 0)}\n(Ref)"
        axA.text(
            xa[i], tot_vals[i] + ymax_a * 0.018, lbl_top, ha="center", va="bottom", fontsize=5.9,
            fontweight="bold" if rat >= 1.3 else "normal", color=C_RED if rat >= 1.3 else "#111111"
        )

    axA.set_xticks(xa)
    axA.set_xticklabels([anc_lbls[a] for a in anc_order], fontsize=6.1, fontweight="bold")
    axA.set_ylim(0, ymax_a)
    axA.set_ylabel("Model-Estimated VUS Burden / 1,000 Individuals")
    axA.set_title("A. gnomAD final Model-Estimated VUS Burden", loc="left", fontweight="bold", pad=32, fontsize=7.0)
    axA.legend(loc="lower center", ncol=2, frameon=True, facecolor="#FFFFFF", edgecolor="#CCCCCC", fontsize=5.9, bbox_to_anchor=(0.49, 1.02))

    # Panel B1: BIDIRECTIONAL Variant-Level Popmax Reclassification Disparity (LB/B Downgrade vs LP/P Upgrade sHRs)
    gsB = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=gs[0, 1], height_ratios=[1.10, 1.15], hspace=0.56)
    axB1 = fig.add_subplot(gsB[0, 0])
    anc_keys = [("EAS vs NFE", "anc_eas"), ("AMR vs NFE", "anc_amr"), ("SAS vs NFE", "anc_sas"), ("AFR vs NFE", "anc_afr")]
    y1 = np.arange(len(anc_keys))[::-1]
    off = 0.16
    axB1.axvline(1.0, color="#555555", linestyle="--", lw=0.85)

    for i, (lbl, k) in enumerate(anc_keys):
        b = fg_ed["downgrade_lbb_adj"][k]
        p = fg_ed["upgrade_lpp_adj"][k]
        # Benign LB/B downgrade (blue circle, shifted up slightly)
        axB1.plot([b["ci_low"], b["ci_high"]], [y1[i] + off, y1[i] + off], color=C_BLUE, lw=1.45)
        axB1.scatter([b["shr"]], [y1[i] + off], color=C_BLUE, s=22, marker="o", edgecolors="#111111", lw=0.4, zorder=4,
                     label="LB/B Downgrade sHR" if i == 0 else None)
        # Pathogenic LP/P upgrade (vermilion diamond, shifted down slightly)
        axB1.plot([p["ci_low"], p["ci_high"]], [y1[i] - off, y1[i] - off], color=C_VERM, lw=1.45)
        axB1.scatter([p["shr"]], [y1[i] - off], color=C_VERM, s=24, marker="D", edgecolors="#111111", lw=0.4, zorder=4,
                     label="LP/P Upgrade sHR" if i == 0 else None)
        # Compact right-side labels
        axB1.text(8.6, y1[i] + off, f"LB/B {rhu(b['shr'],2)} ({fmt_p(b['p'])})", ha="left", va="center", fontsize=5.15, color=C_BLUE, fontweight="bold")
        axB1.text(8.6, y1[i] - off, f"LP/P {rhu(p['shr'],2)} ({fmt_p(p['p'])})", ha="left", va="center", fontsize=5.15, color=C_VERM, fontweight="bold" if p["p"] < 0.05 else "normal")

    axB1.set_xscale("log")
    axB1.set_xlim(0.28, 52.0)
    axB1.xaxis.set_minor_locator(mticker.NullLocator())
    axB1.xaxis.set_minor_formatter(mticker.NullFormatter())
    axB1.set_xticks([0.3, 0.5, 1.0, 2.5, 5.0])
    axB1.set_xticklabels(["0.3", "0.5", "1.0", "2.5", "5.0"], fontsize=6.0)
    axB1.set_yticks(y1)
    axB1.set_yticklabels([lbl for lbl, _ in anc_keys], fontsize=5.95, fontweight="bold")
    axB1.set_ylim(-0.55, 3.55)
    axB1.set_xlabel("AF-Adjusted Variant-Level Popmax sHR (Log Scale; n = 12,649)")
    axB1.set_title("B1. Bidirectional Popmax Reclassification Disparity", loc="left", fontweight="bold", pad=22, fontsize=6.9)
    axB1.legend(loc="lower center", ncol=2, frameon=True, facecolor="#FFFFFF", edgecolor="#CCCCCC", fontsize=5.6, bbox_to_anchor=(0.45, 1.02))

    # Panel B2: Popmax Ancestry of 399 BA1/BS1 Expert-Review Candidates (with Strict High-Conf Callout)
    axB2 = fig.add_subplot(gsB[1, 0])
    z_ancs = ["sas", "afr", "eas", "amr", "nfe"]
    vus_z = np.array([zsum["by_ancestry"].get(a, 0) for a in z_ancs])
    cnf_z = np.array([zsum["conflicting_by_ancestry"].get(a, 0) for a in z_ancs])
    tot_z_anc = vus_z + cnf_z
    xz = np.arange(len(z_ancs))
    axB2.bar(xz, vus_z, width=0.58, color=C_RED, edgecolor="#222222", lw=0.4, label=f"Pure VUS (n={zsum['total_vcep_ba1_bs1']})")
    axB2.bar(xz, cnf_z, bottom=vus_z, width=0.58, color=C_AMBER, edgecolor="#222222", lw=0.4, label=f"Conflicting (n={zsum['conflicting_ba1_bs1']})")
    ymax_z = max(tot_z_anc) * 2.15
    for i, a in enumerate(z_ancs):
        axB2.text(xz[i], tot_z_anc[i] + ymax_z * 0.018, f"{tot_z_anc[i]}\n({vus_z[i]} VUS)", ha="center", va="bottom", fontsize=5.8, fontweight="bold")
    axB2.set_xticks(xz)
    axB2.set_xticklabels([a.upper() for a in z_ancs], fontsize=6.1, fontweight="bold")
    axB2.set_ylim(0, ymax_z)
    axB2.set_ylabel("BA1/BS1 Review Candidates (n)")
    axB2.set_title("B2. Popmax Ancestry of 399 BA1/BS1 Candidates", loc="left", fontweight="bold", pad=6, fontsize=6.9)
    axB2.legend(loc="upper right", frameon=True, facecolor="#FFFFFF", edgecolor="#CCCCCC", fontsize=5.6)

    axB2.text(
        0.99, 0.72,
        f"Total QC-PASS: 399 (401 − 2 QC-fail)\n"
        f"88.5% non-NFE (353/399) | Strict: {ba_aud['strict_high_conf_total']}/399\n"
        f"Pure VUS: 18/18 Popmax (15/18 strict)\n"
        f"Conflicting: 378/381 (99.2%) LB/B vs VUS",
        transform=axB2.transAxes, ha="right", va="top", fontsize=5.15,
        bbox=dict(boxstyle="round,pad=0.20", facecolor="#FFF8E1", edgecolor="#E69F00", lw=0.55),
    )

    save_both(fig, "Figure_3")


# =============================================================================
# SUPP FIGURE S1-S4 (including updated Figure_S2A static-patch vs live-trap note)
# =============================================================================
def make_supp_figure_s1() -> None:
    fig = plt.figure(figsize=(W_IN, 128.0 / 25.4))
    gs = gridspec.GridSpec(1, 2, width_ratios=[1.05, 1.25], left=0.08, right=0.975, top=0.79, bottom=0.14, wspace=0.28)
    c26 = DATA["census_2026_12"]
    gr = c26["longitudinal_growth_25_snapshots"]
    axA = fig.add_subplot(gs[0, 0])
    yrs = [int(r["ym"][:4]) + (int(r["ym"][5:]) - 1) / 12.0 for r in gr]
    tot_k = [r["total"] / 1000.0 for r in gr]
    unres_k = [(r["vus"] + r["conflicting"]) / 1000.0 for r in gr]
    vus_k = [r["vus"] / 1000.0 for r in gr]
    lpp_k = [r["lpp"] / 1000.0 for r in gr]
    lbb_k = [r["lbb"] / 1000.0 for r in gr]
    axA.fill_between(yrs, 0, vus_k, color=C_VERM, alpha=0.16)
    axA.plot(yrs, tot_k, color=C_DARK, lw=1.8, marker="o", markersize=2.6, label="Total Germline Variants")
    axA.plot(yrs, unres_k, color=C_AMBER, lw=1.4, linestyle="--", label="All Unresolved (VUS + Conf.)")
    axA.plot(yrs, vus_k, color=C_VERM, lw=1.7, marker="s", markersize=2.5, label="Pure VUS")
    axA.plot(yrs, lbb_k, color=C_BLUE, lw=1.3, label="Benign / Likely Benign")
    axA.plot(yrs, lpp_k, color=C_TEAL, lw=1.3, label="Pathogenic / Likely Path.")
    for xv, lbl, ytxt in [(2018.83, "BRCA1 SGE /\nCDH1 VCEP", 73.0), (2021.0, "TP53\nVCEP", 73.0), (2023.85, "ENIGMA\n+ gnomAD v4", 90.0)]:
        axA.axvline(xv, color="#778899", linestyle=":", lw=0.85, zorder=1)
        axA.text(xv - 0.24, ytxt, lbl, ha="right", va="top", fontsize=5.85, color="#334455")
    axA.set_xlim(2014.9, 2027.3)
    axA.set_xticks([2015, 2017, 2019, 2021, 2023, 2025, 2027])
    axA.set_ylim(0, max(tot_k) * 1.14)
    axA.set_xlabel("ClinVar Archive Year (25 Semi-Annual Snapshots)")
    axA.set_ylabel("Unique Single-Gene Germline Variants (Thousands)")
    axA.set_title("A. Eleven-Year Growth (2015–2026)", loc="left", fontweight="bold", pad=38, fontsize=7.2)
    axA.legend(loc="lower center", ncol=2, frameon=True, facecolor="#FFFFFF", edgecolor="#CCCCCC", fontsize=6.0, bbox_to_anchor=(0.49, 1.02))
    axA.text(2026.95, tot_k[-1] + 2.0, f"{c26['total_single_gene_germline']:,}", ha="right", va="bottom", fontsize=6.2, fontweight="bold", color=C_DARK)
    axA.text(2026.95, vus_k[-1] + 1.6, f"{c26['total_vus']:,} VUS", ha="right", va="bottom", fontsize=6.0, fontweight="bold", color=C_VERM)

    axB = fig.add_subplot(gs[0, 1])
    by_g = c26["by_gene"]
    yg = np.array([10.3, 9.3, 8.3, 7.3, 6.3, 4.0, 3.0, 2.0, 1.0, 0.0])
    vus_p = np.array([by_g[g]["vus"] / by_g[g]["total"] * 100.0 for g in GENES_10])
    cnf_p = np.array([by_g[g]["conflicting"] / by_g[g]["total"] * 100.0 for g in GENES_10])
    lpp_p = np.array([by_g[g]["lpp"] / by_g[g]["total"] * 100.0 for g in GENES_10])
    lbb_p = np.array([by_g[g]["lbb"] / by_g[g]["total"] * 100.0 for g in GENES_10])
    h = 0.64
    axB.barh(yg, vus_p, height=h, color=C_VERM, edgecolor="#FFFFFF", lw=0.4, label="VUS")
    axB.barh(yg, cnf_p, left=vus_p, height=h, color=C_AMBER, edgecolor="#FFFFFF", lw=0.4, label="Conflicting")
    axB.barh(yg, lpp_p, left=vus_p + cnf_p, height=h, color=C_TEAL, edgecolor="#FFFFFF", lw=0.4, label="LP/P")
    axB.barh(yg, lbb_p, left=vus_p + cnf_p + lpp_p, height=h, color=C_BLUE, edgecolor="#FFFFFF", lw=0.4, label="LB/B")
    axB.axhline(5.15, color="#111111", linestyle="--", lw=1.0)
    axB.text(102.0, 10.75, "Total (3-Star)", ha="left", va="bottom", fontsize=6.0, fontweight="bold", color="#222222")
    for i, g in enumerate(GENES_10):
        y = yg[i]
        axB.text(vus_p[i] / 2.0, y, f"{rhu(vus_p[i], 1)}%", ha="center", va="center", fontsize=6.0, fontweight="bold", color="#FFFFFF")
        axB.text(102.0, y, f"{by_g[g]['total']:,} ({by_g[g]['star_3plus']:,})", ha="left", va="center", fontsize=6.0, color="#111111")
    axB.text(1.0, 5.42, "High-Penetrance (RRM/RRSO/PARPi)", ha="left", va="bottom", fontsize=6.0, fontweight="bold", color="#111111")
    axB.text(1.0, 4.92, "Moderate-Penetrance (MRI/Ovarian)", ha="left", va="top", fontsize=6.0, fontweight="bold", color="#111111")
    axB.set_yticks(yg)
    axB.set_yticklabels(GENES_10, fontsize=6.4, fontweight="bold")
    axB.set_ylim(-0.6, 11.2)
    axB.set_xlim(0, 144.0)
    axB.set_xticks([0, 20, 40, 60, 80, 100])
    axB.set_xlabel("Share of December 2026 Germline Variants (%)")
    axB.set_title("B. December 2026 Composition & 3-Star Coverage", loc="left", fontweight="bold", pad=38, fontsize=7.2)
    axB.legend(loc="lower center", ncol=4, frameon=True, facecolor="#FFFFFF", edgecolor="#CCCCCC", fontsize=6.0, bbox_to_anchor=(0.39, 1.02))
    save_both(fig, "Figure_S1")


def make_supp_figure_s2() -> None:
    fig = plt.figure(figsize=(W_IN, 124.0 / 25.4))
    gs = gridspec.GridSpec(1, 2, width_ratios=[1.12, 1.12], left=0.09, right=0.98, top=0.80, bottom=0.14, wspace=0.32)
    rt = DATA["census_2026_12"]["rad51d_readthrough_time_audit"]
    eut = DATA["census_2026_12"]["rad51d_live_eutils_audit"]

    axA = fig.add_subplot(gs[0, 0])
    yrs = [int(r["ym"][:4]) + (int(r["ym"][5:]) - 1) / 12.0 for r in rt]
    naive = [r["naive_single_symbol_vids"] for r in rt]
    fixed = [r["readthrough_fixed_vids"] for r in rt]
    axA.plot(yrs, fixed, color=C_BLUE, lw=1.8, marker="o", markersize=2.6, label="Readthrough-remediated RAD51D (static TSV)")
    axA.plot(yrs, naive, color=C_VERM, lw=1.5, linestyle="--", marker="s", markersize=2.4, label="Naive exact symbol match (static TSV)")
    axA.fill_between(yrs, naive, fixed, color=C_VERM, alpha=0.18)
    axA.plot([2017.42, 2017.42], [0, 1780], color="#555555", linestyle=":", lw=0.85, zorder=1)
    axA.annotate(
        "Jun 2017+: static TSV\nsymbols patched",
        xy=(2017.42, 346), xytext=(2019.0, 210), ha="left", va="center", fontsize=5.4, color="#333333",
        arrowprops=dict(arrowstyle="->", color="#555555", lw=0.6, shrinkA=1.5, shrinkB=3.0),
    )
    axA.set_xlim(2014.9, 2027.3)
    axA.set_ylim(0, max(fixed) * 1.24)
    axA.set_xlabel("ClinVar Archive Year (2015–2026)")
    axA.set_ylabel("Unique RAD51D Germline Variants (n)")
    axA.set_title("A. RAD51D / RAD51L3-RFFL Readthrough Audit", loc="left", fontweight="bold", pad=32, fontsize=7.0)
    axA.legend(loc="lower center", ncol=1, frameon=True, facecolor="#FFFFFF", edgecolor="#CCCCCC", fontsize=5.85, bbox_to_anchor=(0.49, 1.02))
    axA.text(
        0.03, 0.96,
        f"2015–2016 static TSV drop-out: 92.7%–98.0%\n"
        f"Live 2026 E-utilities 'single_gene[prop]' trap:\n"
        f"  All live: {eut.get('rad51d_all', 0):,} → {eut.get('rad51d_single_gene_trap', 0)} (98.4% lost; 100% SNVs)\n"
        f"  Germline census: 2,159 → 34 (98.4% lost)\n"
        f"  Germline VUS: 944 → 6 (99.4% lost)",
        transform=axA.transAxes, ha="left", va="top", fontsize=5.45, zorder=6,
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#FFF8E1", edgecolor="#E69F00", lw=0.55),
    )

    axB = fig.add_subplot(gs[0, 1])
    xb = np.arange(len(UNROUNDED_MULTIVERSE))
    w = 0.25
    lbb5 = [s[1] for s in UNROUNDED_MULTIVERSE]
    lbb10 = [s[2] for s in UNROUNDED_MULTIVERSE]
    lpp10 = [s[3] for s in UNROUNDED_MULTIVERSE]
    b1 = axB.bar(xb - w, lbb5, width=w, color=C_SKY, edgecolor="#222222", lw=0.4, label="5-Yr LB/B (%)")
    b2 = axB.bar(xb, lbb10, width=w, color=C_BLUE, edgecolor="#222222", lw=0.4, label="10-Yr LB/B (%)")
    b3 = axB.bar(xb + w, lpp10, width=w, color=C_VERM, edgecolor="#222222", lw=0.4, label="10-Yr LP/P (%)")
    ymax_b = max(lbb10) * 1.24
    for bars in (b1, b2, b3):
        for b in bars:
            v = b.get_height()
            axB.text(b.get_x() + b.get_width() / 2, v + ymax_b * 0.015, rhu(v, 1), ha="center", va="bottom", fontsize=6.0)
    axB.set_xticks(xb)
    axB.set_xticklabels([s[0] for s in UNROUNDED_MULTIVERSE], fontsize=5.9, fontweight="bold")
    axB.set_ylim(0, ymax_b)
    axB.set_ylabel("Aalen–Johansen Cumulative Incidence (%)")
    axB.set_title("B. Multiverse First-Exit Sensitivity", loc="left", fontweight="bold", pad=32, fontsize=7.0)
    axB.legend(loc="lower center", ncol=3, frameon=True, facecolor="#FFFFFF", edgecolor="#CCCCCC", fontsize=5.95, bbox_to_anchor=(0.48, 1.02))
    save_both(fig, "Figure_S2")


def make_supp_figure_s3() -> None:
    fig = plt.figure(figsize=(W_IN, 122.0 / 25.4))
    gs = gridspec.GridSpec(1, 2, width_ratios=[1.0, 1.18], left=0.09, right=0.98, top=0.80, bottom=0.14, wspace=0.30)
    ev = DATA["expert_panel_external_validation"]
    en16 = ev["brca_exchange_enigma"]["clinvar_2016_2star_pre_enigma_vs_enigma"]
    er21 = ev["clingen_erepo"]["clinvar_2021_2star_community_vs_erepo"]
    axA = fig.add_subplot(gs[0, 0])
    metrics = ["Overall\nConcordance", "LP/P\nPPV", "LB/B\nNPV"]
    v_en = [en16["concordance_pct"], en16["ppv_lpp_pct"], en16["npv_lbb_pct"]]
    v_er = [106 / 107 * 100.0, 89 / 89 * 100.0, 17 / 18 * 100.0]
    xa = np.arange(len(metrics))
    w = 0.34
    b1 = axA.bar(xa - w / 2, v_en, width=w, color=C_BLUE, edgecolor="#222222", lw=0.4, label=f"Jun 2016 2-Star vs ENIGMA (n={en16['n_2star_def']:,}; 256 pre)")
    b2 = axA.bar(xa + w / 2, v_er, width=w, color=C_TEAL, edgecolor="#222222", lw=0.4, label=f"Dec 2021 2-Star vs eRepo (n={er21['n_2star_def']:,}; all post-2021)")
    for b, v in zip(b1, v_en):
        axA.text(b.get_x() + b.get_width() / 2 - 0.03, v + 0.55, f"{rhu(v, 1)}%", ha="center", va="bottom", fontsize=6.0, fontweight="bold", color=C_BLUE)
    for b, v in zip(b2, v_er):
        axA.text(b.get_x() + b.get_width() / 2 + 0.03, v + 0.55, f"{rhu(v, 1)}%", ha="center", va="bottom", fontsize=6.0, fontweight="bold", color=C_TEAL)
    axA.set_xticks(xa)
    axA.set_xticklabels(metrics, fontsize=6.3, fontweight="bold")
    axA.set_ylim(80, 105)
    axA.set_ylabel("2-Star Community Concordance (%)")
    axA.set_title("A. Retrospective 2-Star vs 3-Star Benchmarks", loc="left", fontweight="bold", pad=32, fontsize=7.0)
    axA.legend(loc="lower center", ncol=1, frameon=True, facecolor="#FFFFFF", edgecolor="#CCCCCC", fontsize=5.95, bbox_to_anchor=(0.49, 1.02))

    axB = fig.add_subplot(gs[0, 1])
    top_p = ev["clingen_erepo"]["top_acmg_codes_lpp"][:6]
    top_b = ev["clingen_erepo"]["top_acmg_codes_lbb"][:6]
    comb = [(f"{r['code']} (LP/P)", r["n"], C_VERM) for r in top_p] + [(f"{r['code']} (LB/B)", r["n"], C_BLUE) for r in top_b]
    yb = np.arange(len(comb))[::-1]
    vals = [v for _, v, _ in comb]
    cols = [c for _, _, c in comb]
    axB.barh(yb, vals, height=0.65, color=cols, edgecolor="#222222", lw=0.35)
    xmax_b = max(vals + [10]) * 1.24
    for i, v in enumerate(vals):
        axB.text(v + xmax_b * 0.02, yb[i], f"{v}", ha="left", va="center", fontsize=6.0, fontweight="bold")
    axB.axhline(5.5, color="#666666", linestyle=":", lw=0.9)
    axB.set_yticks(yb)
    axB.set_yticklabels([lbl for lbl, _, _ in comb], fontsize=6.0, fontweight="bold")
    axB.set_xlim(0, xmax_b)
    axB.set_xlabel("ClinGen eRepo 10-Gene Curations Applying Code (n)")
    axB.set_title("B. ClinGen VCEP ACMG Evidence-Code Drivers", loc="left", fontweight="bold", pad=32, fontsize=7.0)
    save_both(fig, "Figure_S3")


def make_supp_figure_s4() -> None:
    fig = plt.figure(figsize=(W_IN, 132.0 / 25.4))
    gs = gridspec.GridSpec(1, 2, width_ratios=[1.18, 1.08], left=0.085, right=0.98, top=0.79, bottom=0.14, wspace=0.28)
    ed_g = DATA["r_mstate_and_its"]["ever_def_by_gene_aj"]
    c26 = DATA["census_2026_12"]["by_gene"]
    zsum = DATA["cross_ancestry_gnomad_v41"]["ba1_bs1_review_summary"]
    civic_g = DATA["expert_panel_external_validation"]["civic_actionability"]["by_gene"]

    axA = fig.add_subplot(gs[0, 0])
    xs = {g: ed_g[g]["yr_5"]["LBB"]["cif_pct"] for g in GENES_10}
    ys = {g: ed_g[g]["yr_5"]["LPP"]["cif_pct"] for g in GENES_10}
    szs = {g: max(30.0, c26[g]["vus"] / 58.0) for g in GENES_10}
    cols = {g: (C_VERM if g in HIGH_PEN else C_BLUE) for g in GENES_10}
    xmax_a = max(xs.values()) * 1.24
    ymax_a = max(ys.values()) * 1.22
    axA.axhspan(1.5, ymax_a, color="#FEE2E2", alpha=0.35, zorder=0)
    axA.axhline(1.5, color=C_RED, linestyle=":", lw=0.85)
    axA.text(xmax_a * 0.98, ymax_a * 0.96, "Candidate 12–18 mo Lab Re-Query\n(≥1.5% 5-Yr Upgrade Tier)", ha="right", va="top", fontsize=5.85, fontweight="bold", color=C_RED)
    for g in sorted(GENES_10, key=lambda k: szs[k], reverse=True):
        axA.scatter([xs[g]], [ys[g]], s=szs[g], color=cols[g], alpha=0.82, edgecolors="#111111", lw=0.6, zorder=4)
    main_callouts = {
        "TP53": (4.15, 6.47, "left", "center", False),
        "BRCA1": (5.55, 2.22, "left", "bottom", False),
        "BRCA2": (4.75, 0.02, "center", "top", True),
        "CDH1": (6.75, 0.88, "center", "bottom", True),
        "RAD51C": (5.55, 1.18, "left", "bottom", True),
        "RAD51D": (3.15, 0.82, "left", "center", True),
    }
    for g, (tx, ty, ha, va, use_arrow) in main_callouts.items():
        if use_arrow:
            axA.annotate(g, xy=(xs[g], ys[g]), xytext=(tx, ty), ha=ha, va=va, fontsize=5.9, fontweight="bold", color="#111111", zorder=5,
                         arrowprops=dict(arrowstyle="-", color="#666666", lw=0.55, shrinkA=1.5, shrinkB=4.0))
        else:
            axA.text(tx, ty, g, ha=ha, va=va, fontsize=6.0, fontweight="bold", color="#111111", zorder=5)
    axins = inset_axes(axA, width="46%", height="34%", loc="center left", bbox_to_anchor=(0.06, 0.14, 0.92, 0.80), bbox_transform=axA.transAxes)
    axins.set_facecolor("#FFFFFF")
    cluster_genes = ["CHEK2", "BARD1", "ATM", "PALB2"]
    for g in sorted(cluster_genes, key=lambda k: szs[k], reverse=True):
        axins.scatter([xs[g]], [ys[g]], s=szs[g] * 0.72, color=cols[g], alpha=0.84, edgecolors="#111111", lw=0.55, zorder=4)
    ins_labels = {"CHEK2": (1.37, 0.615, "center", "bottom"), "BARD1": (1.68, 0.425, "center", "top"), "ATM": (1.86, 0.615, "center", "bottom"), "PALB2": (2.06, 0.430, "center", "top")}
    for g, (tx, ty, ha, va) in ins_labels.items():
        axins.annotate(g, xy=(xs[g], ys[g]), xytext=(tx, ty), ha=ha, va=va, fontsize=5.5, fontweight="bold", color="#111111", zorder=6,
                       arrowprops=dict(arrowstyle="-", color="#666666", lw=0.45, shrinkA=1.0, shrinkB=3.0))
    axins.set_xlim(1.18, 2.24); axins.set_ylim(0.37, 0.68)
    axins.set_xticks([1.3, 1.7, 2.1]); axins.set_yticks([0.4, 0.5, 0.6])
    axins.tick_params(labelsize=5.2, length=2.2, pad=1.5)
    for sp in ("top", "right", "bottom", "left"):
        axins.spines[sp].set_visible(True); axins.spines[sp].set_color("#555555"); axins.spines[sp].set_linewidth(0.55)
    axins.set_title("Cluster Zoom (4 Genes)", fontsize=5.5, fontweight="bold", pad=2, color="#333333")
    mark_inset(axA, axins, loc1=3, loc2=4, fc="none", ec="#777777", lw=0.55, ls="--")
    h_leg = [
        plt.Line2D([0], [0], marker="o", color="none", markerfacecolor=C_VERM, markeredgecolor="#111111", markersize=5.2, label="High-Penetrance 5 Genes"),
        plt.Line2D([0], [0], marker="o", color="none", markerfacecolor=C_BLUE, markeredgecolor="#111111", markersize=5.2, label="Moderate-Penetrance 5 Genes (area scaled by Dec 2026 VUS)"),
    ]
    axA.set_xlim(0, xmax_a); axA.set_ylim(-0.45, ymax_a)
    axA.set_xlabel("5-Yr Ever-Definitive Downgrade CIF (VUS → LB/B, %)")
    axA.set_ylabel("5-Yr Ever-Definitive Upgrade CIF (VUS → LP/P, %)")
    axA.set_title("A. Exploratory Lab Re-Query Risk Map", loc="left", fontweight="bold", pad=34, fontsize=7.0)
    axA.legend(handles=h_leg, loc="lower center", ncol=1, frameon=True, facecolor="#FFFFFF", edgecolor="#CCCCCC", fontsize=5.75, bbox_to_anchor=(0.48, 1.02))

    axB = fig.add_subplot(gs[0, 1])
    yb = np.arange(len(GENES_10))[::-1]
    vus_cnt = [zsum["by_gene"].get(g, 0) for g in GENES_10]
    cnf_cnt = [zsum["conflicting_by_gene"].get(g, 0) for g in GENES_10]
    tot_z = [a + b for a, b in zip(vus_cnt, cnf_cnt)]
    axB.barh(yb, vus_cnt, height=0.62, color=C_RED, edgecolor="#222222", lw=0.4, label=f"Pure VUS BA1/BS1 (n={zsum['total_vcep_ba1_bs1']})")
    axB.barh(yb, cnf_cnt, left=vus_cnt, height=0.62, color=C_AMBER, edgecolor="#222222", lw=0.4, label=f"Conflicting BA1/BS1 (n={zsum['conflicting_ba1_bs1']})")
    axB.axhline(4.5, color="#666666", linestyle=":", lw=0.9)
    xmax_b = max(tot_z + [10]) * 1.62
    for i, g in enumerate(GENES_10):
        axB.text(tot_z[i] + xmax_b * 0.02, yb[i], f"{tot_z[i]} ({vus_cnt[i]} VUS | CIViC: {civic_g[g]['total']})", ha="left", va="center", fontsize=5.9, color="#111111")
    axB.set_yticks(yb)
    axB.set_yticklabels(GENES_10, fontsize=6.3, fontweight="bold")
    axB.set_xlim(0, xmax_b)
    axB.set_xlabel("BA1/BS1 Expert-Review Candidates (n)")
    axB.set_title("B. BA1/BS1 Candidate Queue & CIViC Density", loc="left", fontweight="bold", pad=34, fontsize=7.0)
    axB.legend(loc="lower center", ncol=1, frameon=True, facecolor="#FFFFFF", edgecolor="#CCCCCC", fontsize=5.95, bbox_to_anchor=(0.48, 1.02))
    save_both(fig, "Figure_S4")


def main() -> None:
    print("[final] Regenerating all 7 publication-grade figures...", flush=True)
    make_main_figure_1()
    make_main_figure_2()
    make_main_figure_3()
    make_supp_figure_s1()
    make_supp_figure_s2()
    make_supp_figure_s3()
    make_supp_figure_s4()
    print("[DONE] All 7 final figures generated in _WORK/figures/.", flush=True)


if __name__ == "__main__":
    main()
