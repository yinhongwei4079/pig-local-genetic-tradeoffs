from __future__ import annotations

"""Rebuild all Project 1 figures with a compact Nature-style visual grammar.

The script intentionally separates scientific emphasis from colour:
* loci, traits and breeds have fixed encodings;
* focal variants have fixed symbols;
* long figure titles stay in the legend rather than on the artwork;
* all panels are drawn at the final 183-mm two-column width.
"""

import math
import os
import re
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import LinearSegmentedColormap, Normalize, TwoSlopeNorm
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Rectangle
from pypdf import PdfReader, PdfWriter


ROOT = Path(os.environ["P1_ANALYSIS_ROOT"]).expanduser().resolve()
OUT = Path(os.environ.get("P1_FIGURE_OUTPUT", "publication_figures_cns_v3")).expanduser().resolve()
MAIN = OUT / "main"
SUPP = OUT / "supplementary"
for directory in (OUT, MAIN, SUPP):
    directory.mkdir(parents=True, exist_ok=True)


# Okabe-Ito inspired palette; colour is never the sole carrier of meaning.
C = {
    "ink": "#202124",
    "muted": "#66727D",
    "grid": "#DDE2E6",
    "pale": "#F4F6F7",
    "pale_red": "#FBE9E3",
    "pale_blue": "#EAF3F8",
    "blue": "#0072B2",       # BFT
    "vermillion": "#D55E00", # LMD / P1L0136
    "green": "#009E73",      # rib
    "magenta": "#CC79A7",    # thoracolumbar count
    "sky": "#56B4E9",        # eQTL
    "orange": "#E69F00",     # sQTL
    "teal": "#008B8B",       # P1L0025 / secondary highlight
    "purple": "#7A5195",
    "grey": "#9AA3AA",
    "light_grey": "#D8DDE1",
    "white": "#FFFFFF",
}

LOCUS_COLOR = {
    "P1L0136": C["vermillion"],
    "P1L0025": C["teal"],
    "P1L0229": "#7B8790",
    "P1L0022": "#9AA3AA",
    "P1L0055": "#BCC2C7",
}
BREED_COLOR = {
    "Duroc": "#7A5195",
    "Landrace": "#0072B2",
    "Yorkshire": "#009E73",
    "Pietrain": "#E69F00",
}
TRAIT_COLOR = {
    "BFT": C["blue"],
    "LMD": C["vermillion"],
    "rib": C["green"],
    "thoracolumbar_vertebrae": C["magenta"],
}

plt.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
        "font.size": 6.6,
        "axes.titlesize": 6.4,
        "axes.labelsize": 6.8,
        "xtick.labelsize": 6.0,
        "ytick.labelsize": 6.0,
        "legend.fontsize": 5.8,
        "axes.linewidth": 0.65,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.major.size": 2.5,
        "ytick.major.size": 2.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.025,
    }
)


def read(rel: str) -> pd.DataFrame:
    path = ROOT / rel
    compression = "gzip" if path.suffix == ".gz" else None
    return pd.read_csv(path, sep="\t", compression=compression)


rank = read("part1_v12/results/tables/Table1_v12_candidate_ranking.tsv")
lava05 = read("part1/results/local/lava_500000.bivar.tsv")
lava1 = read("part1/results/local/lava_1000000.bivar.tsv")
lava2 = read("part1/results/local/lava_2000000.bivar.tsv")
eqtl = read("v23_full_molqtl/results/tables/ST_V23_03_full_eQTL_coloc.tsv")
sqtl = read("v23_full_molqtl/results/tables/ST_V23_04_full_sQTL_coloc.tsv")
leads = read("v23_full_molqtl/results/tables/ST_V23_05_lead_variants.tsv")
ld_audit = read("v23_full_molqtl/results/tables/ST_V23_10_ABCD4_signed_LD_audit.tsv")
collapsed_mol = read("v23_full_molqtl/results/tables/ST_V23_09_collapsed_molecular_mechanisms.tsv")
cs = read("v20_NR_external/results/integration/ST_V20_01_credible_set_summary.tsv")
top_pip = read("v20_NR_external/results/integration/ST_V20_03_top_PIP.tsv")
cs_overlap = read("v20_NR_external/results/integration/ST_V20_05_cross_breed_CS_overlap.tsv")
cond = read("v20_NR_external/results/integration/ST_V20_06_conditional_residual.tsv")
v20_diag = read("v20_NR_external/results/integration/ST_V20_07_z_LD_diagnostics.tsv")
v20_leads = read("v20_NR_external/results/qc/02_regional_leads.tsv")
v13 = read("jasb_v13/results/integrated/JASB_candidate_evidence.tsv")
v19 = read("v19_integrated_replication/results/tables/ST_V19_04_Landrace_region_summary.tsv")
v22_region = read("v22_sunhao_439/results/tables/ST_V22_01_regional_summary.tsv")
v22_frozen = read("v22_sunhao_439/results/tables/ST_V22_02_frozen_marker_results.tsv")
v22_cond = read("v22_sunhao_439/results/tables/ST_V22_04_bidirectional_conditional_approx.tsv")
v22_cross = read("v22_sunhao_439/results/tables/ST_V22_05_cross_trait_summary.tsv")
v22_rib = read("v22_sunhao_439/results/tables/ST_V22_10_rib_received_GCTA.tsv")
v22_tlv = read("v22_sunhao_439/results/tables/ST_V22_11_thoracolumbar_received_GCTA.tsv")
hap = read("v18_haplotype_recombination/results/tables/ST_V18_02_Duroc_haplotype_omnibus.tsv")
sv = read("v16_jasb_mechanism/results/tables/ST_V16_06_Duroc_APBB3_SV_summary.tsv")
sv_all = read("v17_remaining4_sv/results/tables/ST_V17_06_Duroc_SV_conditional.tsv")
gene_annot = read("part1_v12/results/tables/ST_V12_08_gene_annotation_audit.tsv")


KEY_BP = {
    "proximal": 97_147_161,
    "sqtl_bft": 97_570_639,
    "sqtl_lmd": 97_570_736,
    "skeletal": 97_595_573,
    "discovery": 97_600_601,
    "rib": 97_614_602,
    "vrtn_insertion": 97_615_880,
}


def panel(ax, letter: str, title: str | None = None) -> None:
    ax.text(
        -0.12,
        1.06,
        letter,
        transform=ax.transAxes,
        fontsize=8.2,
        fontweight="bold",
        ha="left",
        va="bottom",
        color=C["ink"],
        clip_on=False,
    )
    if title:
        ax.set_title(title, loc="left", fontweight="bold", pad=4.0, color=C["ink"])


def clean(ax, xgrid: bool = False, ygrid: bool = True) -> None:
    ax.tick_params(colors=C["ink"], labelcolor=C["ink"])
    ax.xaxis.label.set_color(C["ink"])
    ax.yaxis.label.set_color(C["ink"])
    for spine in ("left", "bottom"):
        ax.spines[spine].set_color("#6F777D")
    if ygrid:
        ax.grid(axis="y", color=C["grid"], lw=0.45, alpha=0.7)
    if xgrid:
        ax.grid(axis="x", color=C["grid"], lw=0.45, alpha=0.7)
    ax.set_axisbelow(True)


def label_threshold(ax, y: float, text: str, color: str = C["muted"], x: float = 0.99) -> None:
    ax.axhline(y, color=color, lw=0.75, ls=(0, (3, 2)), zorder=1)
    ax.text(
        x,
        y,
        text,
        transform=ax.get_yaxis_transform(),
        ha="right",
        va="bottom",
        fontsize=5.4,
        color=color,
        bbox=dict(fc="white", ec="none", pad=0.4, alpha=0.85),
    )


def label_vthreshold(ax, xval: float, text: str, color: str = C["muted"]) -> None:
    ax.axvline(xval, color=color, lw=0.75, ls=(0, (3, 2)), zorder=1)
    ax.text(
        xval,
        0.98,
        text,
        transform=ax.get_xaxis_transform(),
        ha="left",
        va="top",
        rotation=90,
        fontsize=5.3,
        color=color,
        bbox=dict(fc="white", ec="none", pad=0.35, alpha=0.82),
    )


def save(fig, stem: str, supplementary: bool = False) -> Path:
    target = SUPP if supplementary else MAIN
    pdf = target / f"{stem}.pdf"
    png = target / f"{stem}.png"
    tif = target / f"{stem}.tiff"
    fig.savefig(pdf)
    fig.savefig(png, dpi=360)
    fig.savefig(tif, dpi=600, pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)
    return pdf


def parse_bp(value) -> float:
    if pd.isna(value):
        return np.nan
    hits = re.findall(r"(?<!\d)(\d{5,})(?!\d)", str(value))
    return float(hits[0]) if hits else np.nan


def trait_pair_mask(df: pd.DataFrame, p1: str, p2: str) -> pd.Series:
    return ((df.phen1 == p1) & (df.phen2 == p2)) | ((df.phen1 == p2) & (df.phen2 == p1))


def candidate_window_values() -> pd.DataFrame:
    records = []
    for window, df in [(0.5, lava05), (1.0, lava1), (2.0, lava2)]:
        for row in rank.itertuples():
            subset = df[trait_pair_mask(df, row.phen1, row.phen2)].copy()
            midpoint = (row.start + row.stop) / 2
            subset = subset[(subset.start <= midpoint) & (subset.stop >= midpoint)]
            if subset.empty:
                subset = df[trait_pair_mask(df, row.phen1, row.phen2)].copy()
                subset["distance"] = np.abs((subset.start + subset.stop) / 2 - midpoint)
                subset = subset.nsmallest(1, "distance")
            else:
                subset = subset.nsmallest(1, "q")
            if not subset.empty:
                r = subset.iloc[0]
                rho = float(r.rho)
                if r.phen1 != row.phen1:
                    rho = rho  # correlation is symmetric; retain sign
                records.append({"locus": row.locus, "window_mb": window, "rho": rho, "q": r.q})
    return pd.DataFrame(records)


def evidence_matrix() -> tuple[np.ndarray, list[str], list[str]]:
    order = rank.sort_values("candidate_rank")
    duroc = v13.set_index("locus").get("duroc_replication", pd.Series(dtype=object))
    strong_mol = pd.concat([eqtl, sqtl], ignore_index=True)
    strong_mol = strong_mol[(strong_mol.strong_final == True) & (strong_mol.p12 == 1e-5)]
    mat = []
    for r in order.itertuples():
        status = str(duroc.get(r.locus, ""))
        external = 2 if "region_corrected" in status else 1 if "nominal" in status or "direction" in status else 0
        row = [
            2 if r.local_q < 0.05 and abs(r.local_rho) >= 0.5 else 1,
            2 if r.primary_region_max_h4 >= 0.8 else 1 if r.primary_region_max_h4 >= 0.5 else 0,
            2 if r.primary_parameter_min_h4 >= 0.8 else 1 if r.primary_parameter_min_h4 >= 0.5 else 0,
            external,
            2 if r.locus == "P1L0136" else 0,
            2 if (strong_mol.locus == r.locus).any() else 0,
        ]
        mat.append(row)
    return np.asarray(mat), order.locus.tolist(), ["Local\ncorrelation", "Regional\nPP.H4", "Prior\nrobustness", "External\npopulation", "Skeletal\nbridge", "molQTL\nsupport"]


def draw_matrix(ax, mat, rows, cols, cmap=None, vmin=0, vmax=2, text=True, highlight_row=None):
    if cmap is None:
        cmap = LinearSegmentedColormap.from_list("evidence", [C["white"], "#BFD7E5", C["blue"]])
    im = ax.imshow(mat, aspect="auto", cmap=cmap, vmin=vmin, vmax=vmax)
    ax.set_xticks(range(len(cols)), cols)
    ax.set_yticks(range(len(rows)), rows)
    ax.tick_params(length=0)
    for x in range(len(cols) + 1):
        ax.axvline(x - 0.5, color="white", lw=1)
    for y in range(len(rows) + 1):
        ax.axhline(y - 0.5, color="white", lw=1)
    if text:
        labels = {0: "��", 1: "��", 2: "��"}
        for i in range(mat.shape[0]):
            for j in range(mat.shape[1]):
                ax.text(j, i, labels.get(int(mat[i, j]), f"{mat[i,j]:.2f}"), ha="center", va="center", fontsize=6.3, color=C["ink"])
    if highlight_row is not None:
        idx = rows.index(highlight_row)
        ax.add_patch(Rectangle((-0.5, idx - 0.5), len(cols), 1, fill=False, ec=C["vermillion"], lw=1.2, clip_on=False))
    for spine in ax.spines.values():
        spine.set_visible(False)
    return im


def make_fig1() -> Path:
    fig = plt.figure(figsize=(7.2, 6.45), constrained_layout=True)
    gs = fig.add_gridspec(2, 3, height_ratios=[0.92, 1.08])

    ax = fig.add_subplot(gs[0, 0:2])
    panel(ax, "a", "Five loci were selected for external follow-up")
    ax.axis("off")
    steps = [
        ("7 traits", "85.4 M\nrecords"),
        ("3,051", "trait�Clocus\npairs"),
        ("1,522 / 469", "FDR pairs /\nloci"),
        ("5 loci", "preselected for\nfollow-up"),
        ("P1L0136", "ABCD4-focused\nintegration"),
    ]
    xs = np.linspace(0.08, 0.92, len(steps))
    for i, ((top, bottom), x) in enumerate(zip(steps, xs)):
        fc = C["vermillion"] if i == len(steps) - 1 else (C["blue"] if i < 4 else C["teal"])
        ax.add_patch(FancyBboxPatch((x - 0.072, 0.34), 0.144, 0.34, boxstyle="round,pad=0.012,rounding_size=0.018", fc=fc, ec="none"))
        ax.text(x, 0.555, top, ha="center", va="center", color="white", fontsize=7.3, fontweight="bold")
        ax.text(x, 0.425, bottom, ha="center", va="center", color="white", fontsize=4.75, linespacing=1.05)
        if i < len(steps) - 1:
            ax.add_patch(FancyArrowPatch((x + 0.075, 0.51), (xs[i + 1] - 0.075, 0.51), arrowstyle="-|>", mutation_scale=8, lw=0.8, color=C["muted"]))
    ax.text(0.5, 0.16, "Selection counts and units are stated explicitly; colours show analysis stage, not statistical magnitude.", ha="center", va="center", fontsize=5.5, color=C["muted"])

    ax = fig.add_subplot(gs[0, 2])
    panel(ax, "b", "Local correlations span both directions")
    vals = pd.to_numeric(lava1.rho, errors="coerce").dropna()
    ax.hist(vals, bins=np.linspace(-1, 1, 31), color="#C7D4DD", edgecolor="white", lw=0.35)
    for r in rank.itertuples():
        ax.plot([r.local_rho, r.local_rho], [ax.get_ylim()[1] * 0.91, ax.get_ylim()[1]], lw=1.5, color=LOCUS_COLOR[r.locus])
    ax.set_xlabel("Local genetic correlation")
    ax.set_ylabel("Estimable pairs")
    ax.axvline(0, color=C["ink"], lw=0.65)
    clean(ax)

    ax = fig.add_subplot(gs[1, 0])
    panel(ax, "c", "P1L0136 is the only antagonistic locus")
    d = rank.sort_values("local_rho")
    y = np.arange(len(d))
    xerr = np.vstack([d.local_rho - d.local_rho_lower, d.local_rho_upper - d.local_rho])
    ax.errorbar(d.local_rho, y, xerr=xerr, fmt="none", ecolor=C["muted"], lw=0.85, capsize=2.2)
    for yy, r in enumerate(d.itertuples()):
        marker = "D" if r.locus == "P1L0136" else "o"
        ax.scatter(r.local_rho, yy, s=34 if marker == "D" else 26, marker=marker, c=LOCUS_COLOR[r.locus], ec="black" if r.locus == "P1L0136" else "white", lw=0.55, zorder=3)
    ax.axvline(0, color=C["ink"], lw=0.7)
    ax.set_yticks(y, [f"{r.locus}  {r.phen1}/{r.phen2}" for r in d.itertuples()])
    for tick in ax.get_yticklabels():
        if tick.get_text().startswith("P1L0136"):
            tick.set_fontweight("bold")
    ax.set_xlabel("Local genetic correlation (95% CI)")
    ax.set_xlim(-1.02, 1.02)
    clean(ax)

    ax = fig.add_subplot(gs[1, 1])
    panel(ax, "d", "Priority is not defined by P value alone")
    dd = rank.sort_values("candidate_rank")
    xs = np.abs(dd.local_rho)
    ys = -np.log10(dd.local_q.clip(lower=1e-300))
    for r, x, yv in zip(dd.itertuples(), xs, ys):
        ax.scatter(x, yv, s=34 + 8 * (6 - int(r.candidate_rank)), c=LOCUS_COLOR[r.locus], marker="D" if r.locus == "P1L0136" else "o", ec="black" if r.locus == "P1L0136" else "white", lw=0.55, zorder=3)
        ax.annotate(r.locus, (x, yv), xytext=(3, 3), textcoords="offset points", fontsize=5.4, color=C["ink"])
    ax.set_xlabel("Absolute local correlation")
    ax.set_ylabel("?log10(FDR q)")
    clean(ax)

    ax = fig.add_subplot(gs[1, 2])
    panel(ax, "e", "Direction is stable across 0.5�C2 Mb")
    w = candidate_window_values()
    order = dd.locus.tolist()
    xvals = {0.5: 0, 1.0: 1, 2.0: 2}
    for i, locus in enumerate(order):
        q = w[w.locus == locus].sort_values("window_mb")
        ax.plot([xvals[z] for z in q.window_mb], q.rho, color=LOCUS_COLOR[locus], lw=1.0, alpha=0.9)
        ax.scatter([xvals[z] for z in q.window_mb], q.rho, s=27 if locus == "P1L0136" else 19, c=LOCUS_COLOR[locus], marker="D" if locus == "P1L0136" else "o", ec="white", lw=0.45, label=locus, zorder=3)
    ax.axhline(0, color=C["ink"], lw=0.65)
    ax.set_xticks([0, 1, 2], ["0.5 Mb", "1 Mb", "2 Mb"])
    ax.set_ylabel("Local genetic correlation")
    ax.set_ylim(-1.02, 1.02)
    ax.legend(frameon=False, ncol=2, loc="lower right", handletextpad=0.4, columnspacing=0.8)
    clean(ax)

    return save(fig, "Figure_1_local_architecture_CNS")


def make_fig2() -> Path:
    fig = plt.figure(figsize=(7.2, 6.45), constrained_layout=True)
    gs = fig.add_gridspec(2, 3)
    d = rank.sort_values("candidate_rank").reset_index(drop=True)

    ax = fig.add_subplot(gs[0, 0])
    panel(ax, "a", "Regional PP.H4 remains high across settings")
    metrics = [("primary_parameter_min_h4", "Minimum across priors", "o"), ("primary_region_max_h4", "Primary", "D"), ("duroc_aligned_h4", "Duroc-aligned", "s")]
    y = np.arange(len(d))
    for i, r in d.iterrows():
        vals = [r[m[0]] for m in metrics]
        ax.plot([min(vals), max(vals)], [i, i], color=C["light_grey"], lw=2.0, zorder=1)
        for (col, lab, marker), val in zip(metrics, vals):
            ax.scatter(val, i, marker=marker, s=24, color=LOCUS_COLOR[r.locus], ec="white", lw=0.45, zorder=2)
    ax.axvline(0.8, color=C["muted"], ls=(0, (3, 2)), lw=0.75)
    ax.text(0.802, -0.55, "PP.H4 = 0.80", fontsize=5.2, color=C["muted"], ha="left", va="top")
    ax.set_yticks(y, d.locus)
    ax.invert_yaxis()
    ax.set_xlim(0.75, 1.015)
    ax.set_xlabel("Posterior probability of sharing")
    ax.legend(handles=[Line2D([0], [0], marker=m, color="none", markerfacecolor=C["muted"], markeredgecolor="none", label=lab, markersize=4.5) for _, lab, m in metrics], frameon=False, loc="lower right")
    clean(ax)

    ax = fig.add_subplot(gs[0, 1])
    panel(ax, "b", "Lead positions shift across LD backgrounds")
    for r in d.itertuples():
        x = r.distance_trait1_bp / 1e6
        yv = r.distance_trait2_bp / 1e6
        ax.scatter(x, yv, s=36 if r.locus == "P1L0136" else 27, c=LOCUS_COLOR[r.locus], marker="D" if r.locus == "P1L0136" else "o", ec="white", lw=0.5, zorder=3)
        offs = (4, 4) if r.locus not in {"P1L0022", "P1L0025"} else (4, -8 if r.locus == "P1L0022" else 5)
        ax.annotate(r.locus, (x, yv), xytext=offs, textcoords="offset points", fontsize=5.2)
    for v, txt in [(0.25, "250 kb"), (1.0, "1 Mb")]:
        ax.axvline(v, color=C["grid"], lw=0.7, ls="--")
        ax.axhline(v, color=C["grid"], lw=0.7, ls="--")
        ax.text(v, ax.get_ylim()[1] if ax.get_ylim()[1] else 2.5, txt, fontsize=4.9, color=C["muted"], rotation=90, va="top")
    ax.set_xlabel("Trait-1 lead displacement (Mb)")
    ax.set_ylabel("Trait-2 lead displacement (Mb)")
    clean(ax)

    ax = fig.add_subplot(gs[0, 2])
    panel(ax, "c", "Credible-set overlap is concentrated at P1L0025")
    mat = d[["cs_jaccard_trait1", "cs_jaccard_trait2"]].to_numpy(float)
    for i in range(len(d)):
        for j in range(2):
            value = mat[i, j]
            ax.scatter(j, i, s=22 + 420 * value, c=value, cmap="Blues", vmin=0, vmax=max(0.25, np.nanmax(mat)), ec=LOCUS_COLOR[d.loc[i, "locus"]], lw=0.85)
            ax.text(j, i, f"{value:.2f}", ha="center", va="center", fontsize=5.0)
    ax.set_xticks([0, 1], ["Trait 1", "Trait 2"])
    ax.set_yticks(range(len(d)), [f"{r.locus}\n{r.phen1}/{r.phen2}" for r in d.itertuples()])
    ax.set_xlim(-0.55, 1.55)
    ax.set_ylim(len(d) - 0.5, -0.5)
    ax.tick_params(length=0)
    for spine in ax.spines.values(): spine.set_visible(False)

    def component_track(ax, locus, letter, title):
        panel(ax, letter, title)
        r = d[d.locus == locus].iloc[0]
        rows = ["Discovery trait 1", "Discovery trait 2", "Duroc trait 1", "Duroc trait 2"]
        vals = [parse_bp(r.primary_hit1), parse_bp(r.primary_hit2), parse_bp(r.duroc_aligned_hit1), parse_bp(r.duroc_aligned_hit2)]
        colors = [C["blue"], C["vermillion"], C["blue"], C["vermillion"]]
        markers = ["D", "D", "o", "o"]
        yy = np.arange(4)
        for y0, x0, col, mk in zip(yy, vals, colors, markers):
            ax.scatter(x0 / 1e6, y0, s=32, marker=mk, c=col, ec="black" if mk == "D" else "white", lw=0.5, zorder=3)
        ax.plot([vals[0] / 1e6, vals[2] / 1e6], [0, 2], color=C["light_grey"], lw=1)
        ax.plot([vals[1] / 1e6, vals[3] / 1e6], [1, 3], color=C["light_grey"], lw=1)
        ax.set_yticks(yy, rows)
        ax.invert_yaxis()
        valid = np.asarray([v for v in vals if not np.isnan(v)]) / 1e6
        if len(valid):
            margin = max(0.02, (valid.max() - valid.min()) * 0.18)
            ax.set_xlim(valid.min() - margin, valid.max() + margin)
        ax.set_xlabel(f"SSC{int(r.chr)} position (Mb)")
        clean(ax)

    ax = fig.add_subplot(gs[1, 0])
    component_track(ax, "P1L0136", "d", "P1L0136: displaced regional component")
    ax = fig.add_subplot(gs[1, 1])
    component_track(ax, "P1L0025", "e", "P1L0025: closest component alignment")

    ax = fig.add_subplot(gs[1, 2])
    panel(ax, "f", "Each locus maps to one component class")
    classes = ["Same/partial\nlead", "Nearby\n��250 kb", "Regional\n��1 Mb", "Different\nsubregion"]
    status_to_col = {
        "same_shared_lead": 0,
        "nearby_shared_component_250kb": 1,
        "regional_shared_component_1mb": 2,
        "different_subregion": 3,
    }
    for i, r in d.iterrows():
        j = status_to_col.get(r.cross_ld_status, 3)
        for x in range(4):
            ax.scatter(x, i, s=28, facecolor=LOCUS_COLOR[r.locus] if x == j else "white", edgecolor=LOCUS_COLOR[r.locus], lw=0.9)
        ax.text(j, i, "X", ha="center", va="center", color="white" if j != 3 else C["ink"], fontsize=4.9, fontweight="bold")
    ax.set_xticks(range(4), classes)
    ax.set_yticks(range(len(d)), d.locus)
    ax.set_xlim(-0.55, 3.55)
    ax.set_ylim(len(d) - 0.5, -0.5)
    ax.tick_params(length=0)
    for spine in ax.spines.values(): spine.set_visible(False)

    return save(fig, "Figure_2_component_architecture_CNS")


def make_fig3() -> Path:
    fig = plt.figure(figsize=(7.2, 6.45), constrained_layout=True)
    gs = fig.add_gridspec(2, 3)
    breed_order = ["Duroc", "Landrace", "Yorkshire", "Pietrain"]

    ax = fig.add_subplot(gs[0, 0])
    panel(ax, "a", "Regional leads differ among breeds")
    d = v20_leads[v20_leads.cohort.isin(breed_order)].copy()
    d["cohort"] = pd.Categorical(d.cohort, breed_order, ordered=True)
    d = d.sort_values("cohort")
    y = np.arange(len(d))
    significance = -np.log10(d.P_value.clip(lower=1e-300))
    for i, r in enumerate(d.itertuples()):
        ax.scatter(r.BP / 1e6, i, s=28 + min(58, (-math.log10(r.P_value)) * 0.35), c=BREED_COLOR[str(r.cohort)], marker="D", ec="black", lw=0.45)
        ax.text(r.BP / 1e6 + 0.035, i, f"{r.BP/1e6:.3f} Mb\nP={r.P_value:.1e}", va="center", fontsize=5.0)
    ax.axvspan(97.55, 97.65, color=C["pale_red"], zorder=0)
    ax.set_yticks(y, [f"{b} (n={int(n):,})" for b, n in zip(d.cohort.astype(str), d.N)])
    ax.set_xlim(97.2, 98.75)
    ax.set_ylim(len(d) - 0.5, -0.5)
    ax.set_xlabel("SSC7 regional-lead position")
    clean(ax)
    ax.text(0.02, 0.02, "Point size encodes ?log10(P); signed effects are not compared because leads differ.", transform=ax.transAxes, fontsize=4.9, color=C["muted"], va="bottom")

    ax = fig.add_subplot(gs[0, 1])
    panel(ax, "b", "Duroc carries three credible components")
    cdf = cs.copy()
    cdf["breed"] = pd.Categorical(cdf.breed, breed_order, ordered=True)
    cdf = cdf.sort_values(["breed", "cs"]).reset_index(drop=True)
    yy = np.arange(len(cdf))
    for i, r in cdf.iterrows():
        col = BREED_COLOR[str(r.breed)]
        ax.plot([r.min_bp / 1e6, r.max_bp / 1e6], [i, i], color=col, lw=2.3, solid_capstyle="round")
        ax.scatter(r.lead_bp / 1e6, i, s=24 + 35 * r.lead_pip, marker="D", c=col, ec="black", lw=0.4, zorder=3)
    for bp, style, label in [(KEY_BP["sqtl_bft"], "--", "ABCD4 sQTL"), (KEY_BP["skeletal"], ":", "skeletal"), (KEY_BP["discovery"], "-.", "discovery")]:
        ax.axvline(bp / 1e6, color=C["muted"], lw=0.55, ls=style)
    ax.set_yticks(yy, [f"{r.breed} CS{int(r.cs)}" for r in cdf.itertuples()])
    ax.set_ylim(len(cdf) - 0.5, -0.5)
    ax.set_xlabel("SSC7 position (Mb)")
    ax.set_xlim(97.3, 98.7)
    clean(ax)

    ax = fig.add_subplot(gs[0, 2])
    panel(ax, "c", "Fine-mapping quality differs by component")
    for i, r in cdf.iterrows():
        ax.scatter(r.cs_min_r2, r.cs_size, s=24 + 55 * r.lead_pip, c=BREED_COLOR[str(r.breed)], ec="white", lw=0.45, label=str(r.breed) if int(r.cs) == 1 else None)
        ax.annotate(f"{str(r.breed)[:3]} CS{int(r.cs)}", (r.cs_min_r2, r.cs_size), xytext=(3, 2), textcoords="offset points", fontsize=4.6)
    ax.axvline(0.5, color=C["muted"], ls="--", lw=0.65)
    ax.text(0.505, 0.98, "purity 0.5", transform=ax.get_xaxis_transform(), fontsize=5.0, va="top", color=C["muted"])
    ax.set_xlabel("Credible-set minimum r2")
    ax.set_ylabel("95% credible-set size")
    clean(ax)

    ax = fig.add_subplot(gs[1, 0])
    panel(ax, "d", "Residual components persist after conditioning")
    lead_map = d.set_index(d.cohort.astype(str)).BP.to_dict()
    cc = cond.copy()
    cc["breed"] = pd.Categorical(cc.breed, breed_order, ordered=True)
    cc = cc.sort_values("breed")
    yy = np.arange(len(cc))
    for i, r in enumerate(cc.itertuples()):
        primary = lead_map[str(r.breed)] / 1e6
        residual = r.top_residual_bp / 1e6
        col = BREED_COLOR[str(r.breed)]
        ax.plot([primary, residual], [i, i], color=col, lw=1.1, alpha=0.8)
        ax.scatter(primary, i, s=28, facecolor="white", edgecolor=col, lw=1.0, marker="o", zorder=3)
        ax.scatter(residual, i, s=32, facecolor=col, edgecolor="black", lw=0.4, marker="D", zorder=3)
        ax.text(residual + 0.035, i, f"Pcond={r.min_p_conditional:.1e}", va="center", fontsize=4.9)
    ax.axvspan(97.55, 97.65, color=C["pale_red"], zorder=0)
    ax.set_yticks(yy, cc.breed.astype(str))
    ax.set_ylim(len(cc) - 0.5, -0.5)
    ax.set_xlim(97.2, 98.75)
    ax.set_xlabel("SSC7 position (Mb)")
    ax.legend(handles=[Line2D([0], [0], marker="o", mfc="white", mec=C["muted"], color="none", label="Regional lead", markersize=4), Line2D([0], [0], marker="D", mfc=C["muted"], mec="black", color="none", label="Conditional residual", markersize=4)], frameon=False, loc="lower right")
    clean(ax)

    ax = fig.add_subplot(gs[1, 1])
    panel(ax, "e", "Landrace BFT maps to a distinct subregion")
    lr = v19[v19.locus == "P1L0136"].iloc[0]
    values = pd.DataFrame(
        {
            "label": ["Landrace regional lead", "Discovery-selected coordinate"],
            "bp": [lr.lead_bp, lr.frozen_primary_bp],
            "p": [lr.lead_p, lr.frozen_coordinate_p],
            "marker": ["D", "o"],
            "color": [BREED_COLOR["Landrace"], C["vermillion"]],
        }
    )
    ax.plot(values.bp / 1e6, -np.log10(values.p), color=C["light_grey"], lw=1.0, zorder=1)
    for r in values.itertuples():
        ax.scatter(r.bp / 1e6, -math.log10(r.p), marker=r.marker, s=39, facecolor=r.color if r.marker == "D" else "white", edgecolor=r.color, lw=1.0, zorder=3)
        offset = (5, -18) if r.label.startswith("Landrace") else (5, 5)
        valign = "top" if r.label.startswith("Landrace") else "bottom"
        ax.annotate(f"{r.label}\nP={r.p:.2e}", (r.bp / 1e6, -math.log10(r.p)), xytext=offset,
                    textcoords="offset points", fontsize=4.8, va=valign,
                    arrowprops=dict(arrowstyle="-", lw=0.4, color=C["muted"]))
    label_threshold(ax, -math.log10(lr.regional_alpha), f"regional ��={lr.regional_alpha:.1e}")
    ax.set_xlim(96.1, 97.85)
    ax.set_xlabel("SSC7 position (Mb)")
    ax.set_ylabel("?log10(P)")
    clean(ax)

    ax = fig.add_subplot(gs[1, 2])
    panel(ax, "f", "Duroc supports recurrence, not one shared lead")
    loci = rank.sort_values("candidate_rank").locus.tolist()
    cols = ["Trait\navailable", "Direction", "Nominal", "T1\nregional", "T2\nregional", "Same\ncomponent"]
    mat = np.zeros((len(loci), len(cols)), dtype=int)
    status = v13.set_index("locus").duroc_replication.to_dict()
    for i, loc in enumerate(loci):
        s = str(status.get(loc, ""))
        if "not_testable" in s:
            mat[i, :] = -1
            continue
        mat[i, 0] = 2
        mat[i, 1] = 2 if "direction" in s else 1
        mat[i, 2] = 2 if "nominal" in s or "region_corrected" in s else 1
        mat[i, 3] = 2 if "region_corrected" in s else 1
        mat[i, 4] = 2 if "two_trait" in s else 0
        mat[i, 5] = 0 if "distinct_leads" in s else 1
    cmap = LinearSegmentedColormap.from_list("duroc", [C["white"], "#CFE4EC", C["blue"]])
    draw_matrix(ax, np.where(mat < 0, 0, mat), loci, cols, cmap=cmap, highlight_row="P1L0136")
    ax.set_xticklabels(["Data", "Direction", "Nominal", "T1 reg.", "T2 reg.", "Same comp."], rotation=38, ha="right")
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            if mat[i, j] < 0:
                ax.text(j, i, "NA", ha="center", va="center", fontsize=4.8, color=C["muted"], bbox=dict(fc=C["pale"], ec="none", pad=1.2))

    return save(fig, "Figure_3_cross_population_validation_CNS")


def regional_association(ax, data, trait, letter, title):
    panel(ax, letter, title)
    q = data.sort_values("bp").copy()
    sig = q.p <= float(v22_region.loc[v22_region.trait == trait, "regional_alpha"].iloc[0])
    ax.scatter(q.loc[~sig, "bp"] / 1e6, q.loc[~sig, "minus_log10_p"], s=10, c=C["light_grey"], ec="none", zorder=1)
    ax.scatter(q.loc[sig, "bp"] / 1e6, q.loc[sig, "minus_log10_p"], s=14, c=TRAIT_COLOR[trait], ec="white", lw=0.25, zorder=2)
    markers = [
        (KEY_BP["skeletal"], "*", "97.596-Mb marker", 57),
        (KEY_BP["rib"], "D", "rib lead", 34),
        (KEY_BP["proximal"], "s", "proximal component", 25),
    ]
    for bp, mk, lab, size in markers:
        hit = q.iloc[(q.bp - bp).abs().argsort()[:1]]
        r = hit.iloc[0]
        ax.scatter(r.bp / 1e6, r.minus_log10_p, marker=mk, s=size, c=TRAIT_COLOR[trait] if lab != "proximal component" else C["muted"], ec="black", lw=0.55, zorder=4)
        if (trait == "rib" and lab == "rib lead") or (trait == "thoracolumbar_vertebrae" and lab == "97.596-Mb marker"):
            ax.annotate(
                f"{lab}\nP={r.p:.1e}",
                (r.bp / 1e6, r.minus_log10_p),
                xytext=(5, -18),
                textcoords="offset points",
                fontsize=4.8,
                ha="left",
                va="top",
                arrowprops=dict(arrowstyle="-", lw=0.45, color=C["muted"]),
            )
    ax.axvspan(KEY_BP["sqtl_bft"] / 1e6, KEY_BP["sqtl_lmd"] / 1e6, color=C["orange"], alpha=0.45, lw=0, label="ABCD4 sQTL leads")
    alpha = float(v22_region.loc[v22_region.trait == trait, "regional_alpha"].iloc[0])
    label_threshold(ax, -math.log10(alpha), f"regional ��={alpha:.3g}")
    ax.set_xlim(95.5, 99.5)
    ax.set_xlabel("SSC7 position (Mb)")
    ax.set_ylabel("?log10(P)")
    clean(ax)


def make_fig4() -> Path:
    fig = plt.figure(figsize=(7.2, 6.45), constrained_layout=True)
    gs = fig.add_gridspec(2, 3)

    ax = fig.add_subplot(gs[0, 0])
    regional_association(ax, v22_rib, "rib", "a", "Rib count peaks at 97.6 Mb")
    ax = fig.add_subplot(gs[0, 1])
    regional_association(ax, v22_tlv, "thoracolumbar_vertebrae", "b", "Thoracolumbar count peaks at 97.6 Mb")

    ax = fig.add_subplot(gs[0, 2])
    panel(ax, "c", "Skeletal-trait effects are concordant")
    merged = v22_rib[["SNP", "b", "p"]].merge(v22_tlv[["SNP", "b", "p"]], on="SNP", suffixes=("_rib", "_tlv"), validate="one_to_one")
    alpha = float(v22_region.regional_alpha.iloc[0])
    both = (merged.p_rib <= alpha) & (merged.p_tlv <= alpha)
    one = ((merged.p_rib <= alpha) | (merged.p_tlv <= alpha)) & ~both
    ax.scatter(merged.loc[~(both | one), "b_rib"], merged.loc[~(both | one), "b_tlv"], s=11, c=C["light_grey"], ec="none")
    ax.scatter(merged.loc[one, "b_rib"], merged.loc[one, "b_tlv"], s=15, c="#A7C7D9", ec="white", lw=0.25)
    ax.scatter(merged.loc[both, "b_rib"], merged.loc[both, "b_tlv"], s=17, c=C["purple"], ec="white", lw=0.25)
    focal = {
        "7_97595573": ("*", 58, "97.596 Mb", (7, 2)),
        "7_97614602": ("D", 34, "rib lead", (6, -12)),
        "7_97147161": ("s", 27, "proximal", (6, 7)),
    }
    for snp, (mk, size, label, offset) in focal.items():
        q = merged[merged.SNP == snp]
        if len(q):
            r = q.iloc[0]
            ax.scatter(r.b_rib, r.b_tlv, s=size, marker=mk, c=C["vermillion"] if mk == "*" else C["ink"], ec="black", lw=0.5, zorder=4)
            ax.annotate(label, (r.b_rib, r.b_tlv), xytext=offset, textcoords="offset points", fontsize=4.7)
    lo = min(merged.b_rib.min(), merged.b_tlv.min()) - 0.08
    hi = max(merged.b_rib.max(), merged.b_tlv.max()) + 0.08
    ax.plot([lo, hi], [lo, hi], color=C["muted"], lw=0.7, ls="--")
    ax.axhline(0, color=C["grid"], lw=0.6)
    ax.axvline(0, color=C["grid"], lw=0.6)
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel("Rib-count effect")
    ax.set_ylabel("Thoracolumbar-count effect")
    stats = v22_cross.iloc[0]
    ax.text(0.03, 0.97, f"n={int(stats.n_shared_variants)}\nr��={stats.pearson_beta:.3f}\nrz={stats.pearson_z:.3f}\n{int(stats.same_beta_direction_n)}/{int(stats.n_shared_variants)} same direction", transform=ax.transAxes, va="top", fontsize=5.1, bbox=dict(fc="white", ec=C["grid"], lw=0.5, pad=2.0))
    clean(ax)

    ax = fig.add_subplot(gs[1, 0])
    panel(ax, "d", "Conditioning retains the 97.6-Mb signal")
    rows = []
    for r in v22_cond.itertuples():
        label = "Rib" if r.trait == "rib" else "Thoracolumbar"
        rows.extend(
            [
                (label, "97.596 Mb", r.marker1_marginal_p, r.marker1_conditional_p_approx),
                (label, "97.147 Mb", r.marker2_marginal_p, r.marker2_conditional_p_approx),
            ]
        )
    y = np.arange(len(rows))
    label_x = max(max(-math.log10(p0), -math.log10(p1)) for _, _, p0, p1 in rows) + 2.0
    for i, (trait, comp, p0, p1) in enumerate(rows):
        x0, x1 = -math.log10(p0), -math.log10(p1)
        col = C["green"] if trait == "Rib" else C["magenta"]
        ax.plot([x0, x1], [i, i], color=col, lw=1.2)
        ax.scatter(x0, i, s=28, c=col, marker="o", ec="white", lw=0.45, zorder=3)
        ax.scatter(x1, i, s=28, facecolor="white", edgecolor=col, marker="o", lw=1.0, zorder=3)
        ax.text(label_x, i, f"Pcond={p1:.1e}", va="center", fontsize=4.6)
    ax.set_yticks(y, [f"{a}\n{b}" for a, b, _, _ in rows])
    ax.set_ylim(len(rows) - 0.5, -0.5)
    ax.set_xlim(-2, label_x + 15)
    ax.set_xlabel("?log10(P)")
    ax.legend(handles=[Line2D([0], [0], marker="o", mfc=C["muted"], mec="white", color="none", label="Marginal", markersize=4), Line2D([0], [0], marker="o", mfc="white", mec=C["muted"], color="none", label="Conditional", markersize=4)], frameon=False, loc="lower right")
    clean(ax, xgrid=True, ygrid=False)

    ax = fig.add_subplot(gs[1, 1])
    panel(ax, "e", "ABCD4 splice leads tag the skeletal marker")
    q = ld_audit[(ld_audit.status == "PASS") & (ld_audit.variant2 == "V22_thoracolumbar")].copy()
    q = q[q.breed.isin(["Landrace", "Yorkshire", "Pietrain"])]
    q["breed"] = pd.Categorical(q.breed, ["Landrace", "Yorkshire", "Pietrain"], ordered=True)
    q = q.sort_values(["breed", "variant1"])
    piv_r = q.pivot(index="breed", columns="variant1", values="ALT_coded_signed_r").reindex(["Landrace", "Yorkshire", "Pietrain"])
    piv_r2 = q.pivot(index="breed", columns="variant1", values="r2").reindex(["Landrace", "Yorkshire", "Pietrain"])
    cols = ["ABCD4_sQTL_BFT_lead", "ABCD4_sQTL_LMD_lead"]
    ldmat = piv_r2[cols].to_numpy(float)
    im = ax.imshow(ldmat, cmap="Blues", vmin=0, vmax=1, aspect="auto")
    for i, breed in enumerate(piv_r.index):
        for j, col in enumerate(cols):
            rval = float(piv_r.loc[breed, col])
            r2 = float(piv_r2.loc[breed, col])
            ax.text(j, i, f"r2 {r2:.2f}\nr {rval:+.2f}", ha="center", va="center", fontsize=4.7,
                    color="white" if r2 > 0.62 else C["ink"])
    ax.set_xticks([0, 1], ["BFT sQTL lead", "LMD sQTL lead"])
    ax.set_yticks(range(3), piv_r.index)
    ax.set_xlim(-0.5, 1.5)
    ax.set_ylim(2.5, -0.5)
    ax.tick_params(length=0)
    for spine in ax.spines.values(): spine.set_visible(False)
    fig.colorbar(im, ax=ax, fraction=0.045, pad=0.03, label="r2")
    ax.text(0.5, -0.18, "Cell text gives r2 and ALT-coded signed r", transform=ax.transAxes, ha="center", fontsize=4.8, color=C["muted"])

    ax = fig.add_subplot(gs[1, 2])
    panel(ax, "f", "Signals converge within the 97.6-Mb interval")
    ax.set_xlim(97.34, 97.66)
    ax.set_ylim(0, 4.3)
    ax.set_yticks([])
    genes = {r.gene_name: (r.annotation_start / 1e6, r.annotation_end / 1e6, r.annotation_strand) for r in gene_annot.itertuples() if r.gene_name in {"ALDH6A1", "ABCD4"}}
    for yi, gene in zip([0.8, 1.55], ["ALDH6A1", "ABCD4"]):
        if gene in genes:
            start, end, strand = genes[gene]
            ax.plot([start, end], [yi, yi], color=C["vermillion"] if gene == "ABCD4" else C["teal"], lw=4, solid_capstyle="butt")
            ax.text((start + end) / 2, yi - 0.25, gene, ha="center", va="top", fontstyle="italic", fontweight="bold" if gene == "ABCD4" else "normal", fontsize=5.5)
    ax.scatter(KEY_BP["vrtn_insertion"] / 1e6, 0.34, marker="v", s=28, c=C["muted"], ec="black", lw=0.4)
    ax.text(KEY_BP["vrtn_insertion"] / 1e6, 0.17, "VRTN context", ha="center", va="center", fontsize=4.8)
    marks = [
        (KEY_BP["sqtl_bft"], 3.55, "ABCD4 sQTL", "o", C["orange"], "right"),
        (KEY_BP["skeletal"], 2.80, "skeletal", "*", C["magenta"], "right"),
        (KEY_BP["discovery"], 3.90, "discovery", "D", C["vermillion"], "left"),
        (KEY_BP["rib"], 2.25, "rib lead", "D", C["green"], "left"),
    ]
    for bp, yy0, lab, mk, col, side in marks:
        ax.scatter(bp / 1e6, yy0, marker=mk, s=30 if mk != "*" else 55, c=col, ec="black", lw=0.45)
        dx = -0.006 if side == "right" else 0.006
        ax.text(bp / 1e6 + dx, yy0 + 0.13, lab, ha=side, va="bottom", fontsize=4.7)
        ax.plot([bp / 1e6, bp / 1e6], [1.8, yy0 - 0.13], color=C["grid"], lw=0.55)
    ax.set_xlabel("SSC7 position (Mb)")
    clean(ax, ygrid=False)
    ax.spines["left"].set_visible(False)

    return save(fig, "Figure_4_skeletal_bridge_CNS")


def event_short(value: str) -> str:
    parts = str(value).split(":")
    if len(parts) >= 3 and parts[1].isdigit() and parts[2].isdigit():
        return f"{int(parts[1])/1e6:.3f}�C{int(parts[2])/1e6:.3f} Mb"
    return str(value)


def make_fig5() -> Path:
    fig = plt.figure(figsize=(7.2, 6.45), constrained_layout=True)
    gs = fig.add_gridspec(2, 3)

    ax = fig.add_subplot(gs[0, 0])
    panel(ax, "a", "P1L0136 has the densest sQTL evidence")
    loci = rank.sort_values("candidate_rank").locus.tolist()
    q = pd.concat([eqtl, sqtl], ignore_index=True)
    q = q[(q.strong_final == True) & (q.p12 == 1e-5)]
    counts = q.groupby(["locus", "qtl_type"]).size().unstack(fill_value=0).reindex(loci, fill_value=0)
    for i, loc in enumerate(loci):
        ax.scatter(counts.loc[loc].get("eQTL", 0), i, s=32 + counts.loc[loc].get("eQTL", 0) * 13, c=C["sky"], ec="black" if loc == "P1L0136" else "white", lw=0.55)
        ax.scatter(counts.loc[loc].get("sQTL", 0), i, s=32 + counts.loc[loc].get("sQTL", 0) * 13, c=C["orange"], marker="D", ec="black" if loc == "P1L0136" else "white", lw=0.55)
        ax.text(counts.loc[loc].get("eQTL", 0), i, str(counts.loc[loc].get("eQTL", 0)), ha="center", va="center", fontsize=5.0)
        ax.text(counts.loc[loc].get("sQTL", 0), i, str(counts.loc[loc].get("sQTL", 0)), ha="center", va="center", fontsize=5.0)
    ax.set_yticks(range(len(loci)), loci)
    ax.set_ylim(len(loci) - 0.5, -0.5)
    ax.set_xlabel("Strong gene�Ctrait�Ctissue comparisons")
    ax.legend(handles=[Line2D([0], [0], marker="o", color="none", mfc=C["sky"], label="eQTL", markersize=5), Line2D([0], [0], marker="D", color="none", mfc=C["orange"], label="sQTL", markersize=5)], frameon=False, loc="lower right")
    clean(ax, xgrid=True, ygrid=False)

    ax = fig.add_subplot(gs[0, 1])
    panel(ax, "b", "ABCD4 event colocalizes with both traits")
    p1 = q[q.locus == "P1L0136"].copy()
    key_cols = ["gene_symbol", "qtl_type", "tissue", "phenotype_id"]
    groups = []
    for key, g in p1.groupby(key_cols, dropna=False):
        label = f"{key[0]} | {key[2]} | {key[1]}"
        if key[1] == "sQTL":
            label += f"\n{event_short(key[3])}"
        groups.append((key, label, g))
    groups = sorted(groups, key=lambda item: max(item[2]["PP.H4"]), reverse=True)
    main_event = "7:97574753:97576285:ENSSSCG00000038231"
    for i, (key, label, g) in enumerate(groups):
        if key[3] == main_event and key[2] == "Adipose":
            ax.axhspan(i - 0.42, i + 0.42, color=C["pale_red"], zorder=0)
        trait_rows = {str(r["trait"]): r for _, r in g.iterrows()}
        if "BFT" in trait_rows and "LMD" in trait_rows:
            ax.plot([trait_rows["BFT"]["PP.H4"], trait_rows["LMD"]["PP.H4"]], [i, i], color=C["light_grey"], lw=1.0)
        for trait, mk in [("BFT", "o"), ("LMD", "D")]:
            if trait in trait_rows:
                val = trait_rows[trait]["PP.H4"]
                ax.scatter(val, i, s=26, marker=mk, c=TRAIT_COLOR[trait], ec="black" if key[3] == main_event and key[2] == "Adipose" else "white", lw=0.55, zorder=3)
                if key[3] == main_event and key[2] == "Adipose":
                    ax.text(val - 0.003, i - 0.22 if trait == "BFT" else i + 0.22, f"{val:.3f}", ha="right", va="center", fontsize=4.8)
    ax.axvline(0.8, color=C["muted"], ls="--", lw=0.7)
    ax.set_yticks(range(len(groups)), [x[1] for x in groups])
    ax.set_ylim(len(groups) - 0.5, -0.5)
    ax.set_xlim(0.78, 1.006)
    ax.set_xlabel("PP.H4 at primary prior")
    ax.legend(handles=[Line2D([0], [0], marker="o", color="none", mfc=C["blue"], label="BFT", markersize=4.5), Line2D([0], [0], marker="D", color="none", mfc=C["vermillion"], label="LMD", markersize=4.5)], frameon=False, loc="lower right")
    clean(ax)

    ax = fig.add_subplot(gs[0, 2])
    panel(ax, "c", "Both traits pass the primary prior")
    event = main_event
    sens = sqtl[(sqtl.locus == "P1L0136") & (sqtl.gene_symbol == "ABCD4") & (sqtl.phenotype_id == event) & (sqtl.tissue == "Adipose")]
    ax.axhspan(0.8, 1.0, color="#EAF4EC", zorder=0)
    for trait, marker in [("BFT", "o"), ("LMD", "D")]:
        z = sens[sens.trait == trait].sort_values("p12")
        ax.plot(z.p12, z["PP.H4"], marker=marker, ms=4.2, color=TRAIT_COLOR[trait], lw=1.0, label=trait)
        for _, r in z.iterrows():
            ax.text(r.p12, r["PP.H4"] + 0.025, f"{r['PP.H4']:.3f}", ha="center", fontsize=4.7, color=TRAIT_COLOR[trait])
    ax.axvline(1e-5, color=C["ink"], lw=0.7, ls="--")
    ax.text(1e-5, 0.03, "primary prior", rotation=90, ha="right", va="bottom", fontsize=4.9)
    ax.axhline(0.8, color=C["muted"], lw=0.65, ls="--")
    ax.set_xscale("log")
    ax.set_ylim(0, 1.03)
    ax.set_xlabel("Shared-causal prior (p12)")
    ax.set_ylabel("PP.H4")
    ax.legend(frameon=False, loc="lower right")
    clean(ax)

    ax = fig.add_subplot(gs[1, 0])
    panel(ax, "d", "Trait and splice effects have distinct directions")
    lead = leads[(leads.locus == "P1L0136") & (leads.gene_symbol == "ABCD4") & (leads.phenotype_id == event) & (leads.tissue == "Adipose") & (leads.trait.isin(["BFT", "LMD"]))].drop_duplicates("trait").set_index("trait")
    mat = lead.loc[["BFT", "LMD"], ["gwas_beta", "molqtl_beta"]].to_numpy(float)
    norm = TwoSlopeNorm(vmin=-max(abs(mat).max(), 1e-6), vcenter=0, vmax=max(abs(mat).max(), 1e-6))
    im = ax.imshow(mat, cmap="RdBu_r", norm=norm, aspect="auto")
    ax.set_xticks([0, 1], ["GWAS effect", "sQTL effect"])
    ax.set_yticks([0, 1], ["BFT", "LMD"])
    for i, trait in enumerate(["BFT", "LMD"]):
        row = lead.loc[trait]
        vals = [(row.gwas_beta, row.gwas_p), (row.molqtl_beta, row.molqtl_p)]
        for j, (beta, p) in enumerate(vals):
            ax.text(j, i, f"��={beta:+.3f}\nP={p:.1e}", ha="center", va="center", fontsize=5.1, color="white" if abs(beta) > 0.45 else C["ink"])
    for spine in ax.spines.values(): spine.set_visible(False)

    ax = fig.add_subplot(gs[1, 1])
    panel(ax, "e", "Molecular leads are 97 bp apart")
    ax.set_xlim(97.568, 97.578)
    ax.set_ylim(0, 3.2)
    ax.set_yticks([])
    g = gene_annot[gene_annot.gene_name == "ABCD4"].iloc[0]
    ax.plot([g.annotation_start / 1e6, g.annotation_end / 1e6], [0.55, 0.55], color=C["vermillion"], lw=4, solid_capstyle="butt")
    ax.text((g.annotation_start + g.annotation_end) / 2e6, 0.24, "ABCD4", ha="center", fontstyle="italic", fontweight="bold", fontsize=5.5)
    ax.plot([97.574753, 97.576285], [1.2, 1.2], color=C["orange"], lw=2.7)
    ax.text((97.574753 + 97.576285) / 2, 1.42, "shared adipose splice event", ha="center", fontsize=5.0)
    for bp, trait, col, xtext, ha in [
        (KEY_BP["sqtl_bft"], "BFT lead", C["blue"], 97.5692, "left"),
        (KEY_BP["sqtl_lmd"], "LMD lead", C["vermillion"], 97.5769, "right"),
    ]:
        x = bp / 1e6
        ax.plot([x, x], [1.75, 2.32], color=col, lw=1.0)
        ax.scatter(x, 2.32, s=35, c=col, ec="black", lw=0.45)
        ax.annotate(
            f"{trait}\n{bp:,}",
            (x, 2.32),
            xytext=(xtext, 2.58),
            textcoords="data",
            ha=ha,
            va="bottom",
            fontsize=4.7,
            arrowprops=dict(arrowstyle="-", lw=0.45, color=col),
        )
    x1, x2 = KEY_BP["sqtl_bft"] / 1e6, KEY_BP["sqtl_lmd"] / 1e6
    ax.annotate("", xy=(x2, 2.98), xytext=(x1, 2.98), arrowprops=dict(arrowstyle="|-|", lw=0.75, color=C["ink"]))
    ax.text((x1 + x2) / 2, 3.02, "97 bp", ha="center", va="bottom", fontsize=5.0)
    ld_pair = ld_audit[(ld_audit.status == "PASS") & (ld_audit.variant1 == "ABCD4_sQTL_BFT_lead") & (ld_audit.variant2 == "ABCD4_sQTL_LMD_lead")]
    label = "   ".join(f"{r.breed} r2={r.r2:.3f}" for r in ld_pair.itertuples())
    ax.text(0.5, 0.02, label, transform=ax.transAxes, ha="center", va="bottom", fontsize=4.6, color=C["muted"])
    ax.set_xlabel("SSC7 position (Mb)")
    clean(ax, ygrid=False)
    ax.spines["left"].set_visible(False)

    ax = fig.add_subplot(gs[1, 2])
    panel(ax, "f", "Evidence converges on ABCD4")
    ax.axis("off")
    stages = [
        ("Local architecture", "BFT�CLMD �� = ?0.669"),
        ("Molecular convergence", "same ABCD4 adipose event\nPP.H4 = 0.962 / 0.979"),
        ("Population stability", "two leads 97 bp apart\nr2 = 0.904�C0.939"),
        ("Anatomical bridge", "rib and thoracolumbar\nsignals at 97.6 Mb"),
    ]
    ys = [0.84, 0.62, 0.40, 0.18]
    for i, ((head, detail), y0) in enumerate(zip(stages, ys)):
        col = C["vermillion"] if i == 1 else C["blue"]
        ax.add_patch(FancyBboxPatch((0.04, y0 - 0.075), 0.61, 0.13, boxstyle="round,pad=0.012,rounding_size=0.015", fc="white", ec=col, lw=1.05))
        ax.text(0.08, y0 + 0.018, head, ha="left", va="center", fontsize=5.7, fontweight="bold")
        ax.text(0.08, y0 - 0.032, detail, ha="left", va="center", fontsize=4.9, color=C["muted"])
        if i < 3:
            ax.add_patch(FancyArrowPatch((0.36, y0 - 0.08), (0.36, ys[i + 1] + 0.08), arrowstyle="-|>", mutation_scale=7, lw=0.75, color=C["muted"]))
    for label, detail, y0, col in [
        ("ALDH6A1", "secondary\nmolecular program", 0.58, C["teal"]),
        ("VRTN", "regional skeletal\ncontext", 0.31, C["muted"]),
    ]:
        ax.add_patch(FancyBboxPatch((0.70, y0 - 0.085), 0.28, 0.15, boxstyle="round,pad=0.01", fc=C["pale"], ec=col, lw=0.8, ls="--"))
        ax.text(0.84, y0 + 0.018, label, ha="center", va="center", fontsize=5.3, fontstyle="italic", fontweight="bold")
        ax.text(0.84, y0 - 0.040, detail, ha="center", va="center", fontsize=4.3, color=C["muted"])

    return save(fig, "Figure_5_ABCD4_mechanism_CNS")


def make_s1() -> Path:
    fig = plt.figure(figsize=(7.2, 6.45), constrained_layout=True)
    gs = fig.add_gridspec(2, 3)
    comparisons = [(lava05, lava1, "0.5 Mb", "1 Mb"), (lava1, lava2, "1 Mb", "2 Mb")]
    for k, (left, right, lab1, lab2) in enumerate(comparisons):
        ax = fig.add_subplot(gs[0, k])
        panel(ax, chr(97 + k), f"Selected loci: {lab1} versus {lab2}")
        key = ["chr", "phen1", "phen2"]
        # Nearest-midpoint matching within chromosome and trait pair.
        l = left.copy(); r = right.copy()
        l["mid"] = (l.start + l.stop) / 2; r["mid"] = (r.start + r.stop) / 2
        pts = []
        for rr in rank.itertuples():
            ql = l[trait_pair_mask(l, rr.phen1, rr.phen2)].copy(); qr = r[trait_pair_mask(r, rr.phen1, rr.phen2)].copy()
            if len(ql) and len(qr):
                mid = (rr.start + rr.stop) / 2
                a = ql.loc[(ql.mid - mid).abs().idxmin()]
                b = qr.loc[(qr.mid - mid).abs().idxmin()]
                pts.append((rr.locus, a.rho, b.rho))
        # Only selected loci are plotted; quantile-paired backgrounds would not
        # represent matched genomic windows and could imply spurious concordance.
        ax.plot([-1, 1], [-1, 1], color=C["muted"], lw=0.7, ls="--")
        label_offsets = {
            "P1L0136": (4, 3),
            "P1L0025": (4, 3),
            "P1L0055": (4, -10),
            "P1L0022": (-30, 5),
            "P1L0229": (4, -10),
        }
        for loc, x, y in pts:
            ax.scatter(x, y, s=27 if loc == "P1L0136" else 20, c=LOCUS_COLOR[loc], marker="D" if loc == "P1L0136" else "o", ec="black" if loc == "P1L0136" else "white", lw=0.45)
            ax.annotate(loc, (x, y), xytext=label_offsets[loc], textcoords="offset points", fontsize=4.7)
        ax.set_xlabel(f"{lab1} local correlation")
        ax.set_ylabel(f"{lab2} local correlation")
        ax.set_xlim(-1, 1); ax.set_ylim(-1, 1)
        clean(ax)
    ax = fig.add_subplot(gs[0, 2])
    panel(ax, "c", "Direction is stable across windows")
    w = candidate_window_values(); order = rank.sort_values("candidate_rank").locus.tolist()
    piv = w.pivot(index="locus", columns="window_mb", values="rho").reindex(order)
    im = ax.imshow(piv.to_numpy(), cmap="RdBu_r", norm=TwoSlopeNorm(vmin=-1, vcenter=0, vmax=1), aspect="auto")
    ax.set_xticks(range(3), ["0.5 Mb", "1 Mb", "2 Mb"]); ax.set_yticks(range(len(order)), order)
    for i in range(len(order)):
        for j in range(3): ax.text(j, i, f"{piv.iloc[i,j]:.2f}", ha="center", va="center", fontsize=5.0, color="white" if abs(piv.iloc[i,j]) > 0.55 else C["ink"])
    fig.colorbar(im, ax=ax, fraction=0.045, pad=0.03, label="Local correlation")
    ax.add_patch(Rectangle((-0.5, -0.5), 3, 1, fill=False, ec=C["vermillion"], lw=1.1))

    ax = fig.add_subplot(gs[1, 0])
    panel(ax, "d", "Reference matching passes for all traits")
    # Rank table stores the integrated QC outcome; raw fractions are in the part-1 QC table.
    hq = read("part1/results/qc/harmonization_qc.tsv")
    hq = hq.sort_values("match_fraction")
    y = np.arange(len(hq))
    ax.scatter(hq.match_fraction, y, s=23, c=np.where(hq.status == "PASS", C["blue"], C["vermillion"]), ec="white", lw=0.4)
    ax.set_yticks(y, hq.trait)
    ax.axvline(0.10, color=C["muted"], ls="--", lw=0.7)
    ax.text(0.102, -0.55, "QC threshold", fontsize=5.0, color=C["muted"])
    ax.set_xlabel("LD-reference match fraction")
    clean(ax, xgrid=True, ygrid=False)

    ax = fig.add_subplot(gs[1, 1:3])
    panel(ax, "e", "Regional colocalization is robust to prior choice")
    dd = rank.sort_values("candidate_rank").reset_index(drop=True)
    yy = np.arange(len(dd))
    for i, r in dd.iterrows():
        ax.plot([r.primary_parameter_min_h4, r.primary_region_max_h4], [i, i], color=LOCUS_COLOR[r.locus], lw=1.3)
        ax.scatter(r.primary_region_max_h4, i, s=28, c=LOCUS_COLOR[r.locus], marker="D", ec="white", lw=0.4)
        ax.scatter(r.primary_parameter_min_h4, i, s=28, facecolor="white", edgecolor=LOCUS_COLOR[r.locus], marker="o", lw=1.0)
        ax.text(r.primary_parameter_min_h4 - 0.006, i, f"{r.primary_parameter_min_h4:.2f}", ha="right", va="center", fontsize=4.8)
    ax.axvline(0.8, color=C["muted"], ls="--", lw=0.7)
    ax.set_yticks(yy, dd.locus); ax.set_ylim(len(dd)-0.5, -0.5); ax.set_xlim(0.75, 1.015)
    ax.set_xlabel("PP.H4")
    ax.legend(handles=[Line2D([0],[0],marker="D",mfc=C["muted"],mec="white",color="none",label="Primary",markersize=4.5),Line2D([0],[0],marker="o",mfc="white",mec=C["muted"],color="none",label="Minimum across priors",markersize=4.5)],frameon=False,loc="lower right")
    clean(ax)
    return save(fig, "Figure_S1_LAVA_sensitivity_CNS", True)


def make_s2() -> Path:
    fig, ax = plt.subplots(figsize=(7.2, 4.8), constrained_layout=True)
    panel(ax, "a", "Five selected loci show distinct evidence profiles")
    d = rank.sort_values("candidate_rank").reset_index(drop=True)
    columns = ["Local ��", "Primary\nPP.H4", "Prior-min\nPP.H4", "Duroc\nPP.H4", "QTL\ncount", "Exact-trait\nrecurrence"]
    data = np.column_stack([d.local_rho, d.primary_region_max_h4, d.primary_parameter_min_h4, d.duroc_aligned_h4, d.qtl_mechanism_n, d.pigbiobank_exact_sig_n])
    ax.set_xlim(-0.5, len(columns)-0.5); ax.set_ylim(len(d)-0.5, -0.5)
    for i, r in d.iterrows():
        ax.axhspan(i-0.5, i+0.5, color=C["pale_red"] if r.locus == "P1L0136" else ("white" if i%2==0 else C["pale"]), zorder=0)
        for j, val in enumerate(data[i]):
            if j == 0:
                col = plt.cm.RdBu_r((val+1)/2); size=118
                label=f"{val:.2f}"
            elif j <= 3:
                col = plt.cm.Blues(0.25+0.7*val); size=112
                label=f"{val:.2f}"
            else:
                col = LOCUS_COLOR[r.locus]; size=40+16*float(val)
                label=f"{int(val)}"
            ax.scatter(j,i,s=size,c=[col],ec="black" if r.locus=="P1L0136" else "white",lw=0.55)
            ax.text(j,i,label,ha="center",va="center",fontsize=5.4,color="white" if (j<=3 and abs(val)>0.65) else C["ink"])
    ax.set_xticks(range(len(columns)),columns); ax.set_yticks(range(len(d)),[f"{r.locus}  {r.phen1}/{r.phen2}" for r in d.itertuples()]); ax.tick_params(length=0)
    for spine in ax.spines.values(): spine.set_visible(False)
    return save(fig, "Figure_S2_five_locus_evidence_CNS", True)


def make_s3() -> Path:
    fig = plt.figure(figsize=(7.2, 6.45), constrained_layout=True)
    gs = fig.add_gridspec(2, 3)
    breed_order=["Duroc","Landrace","Yorkshire","Pietrain"]
    cdf=cs.copy(); cdf["breed"]=pd.Categorical(cdf.breed,breed_order,ordered=True); cdf=cdf.sort_values(["breed","cs"]).reset_index(drop=True)
    ax=fig.add_subplot(gs[0,0:2]); panel(ax,"a","Credible-set intervals span breed-specific components")
    for i,r in cdf.iterrows():
        col=BREED_COLOR[str(r.breed)]; ax.plot([r.min_bp/1e6,r.max_bp/1e6],[i,i],lw=2.5,color=col); ax.scatter(r.lead_bp/1e6,i,s=24+40*r.lead_pip,marker="D",c=col,ec="black",lw=.4)
    for bp,lab in [(KEY_BP['sqtl_bft'],'ABCD4 sQTL'),(KEY_BP['skeletal'],'skeletal'),(KEY_BP['discovery'],'discovery')]: ax.axvline(bp/1e6,color=C['muted'],lw=.55,ls='--')
    ax.set_yticks(range(len(cdf)),[f"{r.breed} CS{int(r.cs)}" for r in cdf.itertuples()]); ax.set_ylim(len(cdf)-.5,-.5); ax.set_xlim(97.3,98.7); ax.set_xlabel('SSC7 position (Mb)'); clean(ax)
    ax=fig.add_subplot(gs[0,2]); panel(ax,"b","Credible-set purity and size")
    for r in cdf.itertuples(): ax.scatter(r.cs_min_r2,r.cs_size,s=25+45*r.lead_pip,c=BREED_COLOR[str(r.breed)],ec='white',lw=.4)
    ax.axvline(.5,color=C['muted'],ls='--',lw=.7); ax.set_xlabel('Minimum r2'); ax.set_ylabel('Credible-set size'); clean(ax)
    ax=fig.add_subplot(gs[1,0]); panel(ax,"c","Pairwise credible-set overlap is sparse")
    labels=sorted(set([f"{r.breed1} CS{int(r.cs1)}" for r in cs_overlap.itertuples()]+[f"{r.breed2} CS{int(r.cs2)}" for r in cs_overlap.itertuples()]))
    mat=np.zeros((len(labels),len(labels))); idx={x:i for i,x in enumerate(labels)}
    for r in cs_overlap.itertuples():
        a=f"{r.breed1} CS{int(r.cs1)}"; b=f"{r.breed2} CS{int(r.cs2)}"; mat[idx[a],idx[b]]=mat[idx[b],idx[a]]=r.jaccard
    np.fill_diagonal(mat,1)
    im=ax.imshow(mat,cmap='Blues',vmin=0,vmax=1); ax.set_xticks(range(len(labels)),labels,rotation=45,ha='right'); ax.set_yticks(range(len(labels)),labels)
    for i in range(len(labels)):
        for j in range(len(labels)):
            if i>=j: ax.text(j,i,f"{mat[i,j]:.2f}",ha='center',va='center',fontsize=4.5,color='white' if mat[i,j]>.55 else C['ink'])
    fig.colorbar(im,ax=ax,fraction=.045,pad=.03,label='Jaccard')
    ax=fig.add_subplot(gs[1,1]); panel(ax,"d","Signed-LD diagnostics pass in all breeds")
    dg=v20_diag.copy(); dg['breed']=pd.Categorical(dg.breed,breed_order,ordered=True); dg=dg.sort_values('breed')
    ax.scatter(dg.s_null_mle,range(len(dg)),s=30,c=[BREED_COLOR[str(x)] for x in dg.breed],ec='white',lw=.4); ax.axvline(0,color=C['ink'],lw=.6); ax.set_yticks(range(len(dg)),dg.breed.astype(str)); ax.set_xlabel('Null-scaling MLE'); clean(ax,xgrid=True,ygrid=False)
    ax=fig.add_subplot(gs[1,2]); panel(ax,"e","Residual component strength after conditioning")
    cc=cond.copy(); cc['breed']=pd.Categorical(cc.breed,breed_order,ordered=True); cc=cc.sort_values('breed')
    yy=range(len(cc)); vals=-np.log10(cc.min_p_conditional); ax.barh(list(yy),vals,color=[BREED_COLOR[str(x)] for x in cc.breed]); ax.set_yticks(list(yy),cc.breed.astype(str)); ax.invert_yaxis(); ax.set_xlabel('?log10(min conditional P)'); clean(ax,xgrid=True,ygrid=False)
    return save(fig,"Figure_S3_multibreed_NR_finemap_CNS",True)


def make_s4() -> Path:
    fig=plt.figure(figsize=(7.2,6.45),constrained_layout=True); gs=fig.add_gridspec(2,3)
    ax=fig.add_subplot(gs[0,0]); regional_association(ax,v22_rib,'rib','a','Rib regional association')
    ax=fig.add_subplot(gs[0,1]); regional_association(ax,v22_tlv,'thoracolumbar_vertebrae','b','Thoracolumbar regional association')
    ax=fig.add_subplot(gs[0,2]); panel(ax,'c','Focal-marker effects in both skeletal traits')
    focal_ids=['7_97147161','7_97595573','7_97614602']; rows=[]
    for trait,df in [('Rib',v22_rib),('Thoracolumbar',v22_tlv)]:
        for snp in focal_ids:
            q=df[df.SNP==snp]
            if len(q): rows.append((trait,snp,q.b.iloc[0],q.se.iloc[0]))
    yy=np.arange(len(rows))
    for i,(trait,snp,b,se) in enumerate(rows):
        col=C['green'] if trait=='Rib' else C['magenta']; ax.errorbar(b,i,xerr=1.96*se,fmt='o',color=col,ecolor=col,capsize=2,lw=.8)
    ax.axvline(0,color=C['ink'],lw=.65); ax.set_yticks(yy,[f"{t} | {s.replace('7_','')}" for t,s,_,_ in rows]); ax.set_ylim(len(rows)-.5,-.5); ax.set_xlabel('A1 effect (95% CI)'); clean(ax)
    ax=fig.add_subplot(gs[1,0]); panel(ax,'d','Skeletal effects are concordant')
    m=v22_rib[['SNP','b','p']].merge(v22_tlv[['SNP','b','p']],on='SNP',suffixes=('_rib','_tlv'),validate='one_to_one'); ax.scatter(m.b_rib,m.b_tlv,s=12,c=C['light_grey'])
    legend_handles=[]
    for snp,mk,col,label in [
        ('7_97595573','*',C['vermillion'],'97.596 Mb'),
        ('7_97614602','D',C['green'],'rib lead'),
        ('7_97147161','s',C['muted'],'97.147 Mb'),
    ]:
        q=m[m.SNP==snp]
        if len(q):
            ax.scatter(q.b_rib,q.b_tlv,s=45 if mk=='*' else 28,marker=mk,c=col,ec='black',lw=.45)
            legend_handles.append(Line2D([0],[0],marker=mk,color='none',mfc=col,mec='black',label=label,markersize=4.5))
    lo=min(m.b_rib.min(),m.b_tlv.min())-.05; hi=max(m.b_rib.max(),m.b_tlv.max())+.05; ax.plot([lo,hi],[lo,hi],ls='--',lw=.7,color=C['muted']); ax.set_xlim(lo,hi); ax.set_ylim(lo,hi); ax.set_xlabel('Rib effect'); ax.set_ylabel('Thoracolumbar effect'); ax.legend(handles=legend_handles,frameon=False,loc='upper left'); clean(ax)
    ax=fig.add_subplot(gs[1,1]); panel(ax,'e','Both components persist after conditioning')
    rows=[]
    for r in v22_cond.itertuples():
        trait='Rib' if r.trait=='rib' else 'Thoracolumbar'; rows.extend([(trait,'97.596 Mb',r.marker1_marginal_p,r.marker1_conditional_p_approx),(trait,'97.147 Mb',r.marker2_marginal_p,r.marker2_conditional_p_approx)])
    label_x=max(max(-math.log10(p0),-math.log10(p1)) for _,_,p0,p1 in rows)+2
    for i,(t,cpt,p0,p1) in enumerate(rows):
        col=C['green'] if t=='Rib' else C['magenta']; x0=-math.log10(p0); x1=-math.log10(p1); ax.plot([x0,x1],[i,i],color=col,lw=1); ax.scatter(x0,i,s=23,c=col); ax.scatter(x1,i,s=23,facecolor='white',edgecolor=col,lw=.9); ax.text(label_x,i,f"{p1:.1e}",va='center',fontsize=4.5)
    ax.set_yticks(range(len(rows)),[f"{t}\n{cpt}" for t,cpt,_,_ in rows]); ax.set_ylim(len(rows)-.5,-.5); ax.set_xlim(-2,label_x+15); ax.set_xlabel('?log10(P)'); clean(ax,xgrid=True,ygrid=False)
    ax=fig.add_subplot(gs[1,2]); panel(ax,'f','Focal-variant LD in the 439-pig cohort')
    focal=['7_97147161','7_97595573','7_97614602']; freq=pd.concat([v22_rib[['SNP','Freq']],v22_tlv[['SNP','Freq']]]).drop_duplicates('SNP').set_index('SNP').Freq
    # Available summary-LD is the bidirectional pair; diagonal/frequency audit remains explicit.
    mat=np.eye(3); r2=float(v22_cond.r2.iloc[0]); mat[0,1]=mat[1,0]=r2; mat[0,2]=mat[2,0]=np.nan; mat[1,2]=mat[2,1]=np.nan
    masked=np.ma.masked_invalid(mat); im=ax.imshow(masked,cmap='Blues',vmin=0,vmax=1)
    ax.set_xticks(range(3),[x.replace('7_','') for x in focal],rotation=35,ha='right'); ax.set_yticks(range(3),[x.replace('7_','') for x in focal])
    for i in range(3):
        for j in range(3): ax.text(j,i,'NA' if np.isnan(mat[i,j]) else f"{mat[i,j]:.2f}",ha='center',va='center',fontsize=5,color='white' if not np.isnan(mat[i,j]) and mat[i,j]>.55 else C['ink'])
    fig.colorbar(im,ax=ax,fraction=.045,pad=.03,label='r2'); ax.text(.5,-.30,'All 176 effect-allele sets matched the regional VCF.',transform=ax.transAxes,ha='center',fontsize=4.8,color=C['muted'])
    return save(fig,'Figure_S4_439pig_validation_CNS',True)


def make_s5() -> Path:
    fig=plt.figure(figsize=(7.2,5.9),constrained_layout=True); gs=fig.add_gridspec(2,3)
    ax=fig.add_subplot(gs[0,0]); panel(ax,'a','APBB3 deletion has weak Duroc trait effects')
    rows=[('BF',sv.BF_beta.iloc[0],sv.BF_p.iloc[0]),('LMP',sv.LMP_beta.iloc[0],sv.LMP_p.iloc[0])]
    for i,(trait,b,p) in enumerate(rows): ax.scatter(b,i,s=30,c=C['blue'] if trait=='BF' else C['green'],ec='black',lw=.4); ax.text(b+.01,i,f"��={b:+.3f}; P={p:.3f}",va='center',fontsize=5)
    ax.axvline(0,color=C['ink'],lw=.65); ax.set_yticks(range(2),[x[0] for x in rows]); ax.set_ylim(1.5,-.5); ax.set_xlabel('Marginal effect'); clean(ax,xgrid=True,ygrid=False)
    ax=fig.add_subplot(gs[0,1:3]); panel(ax,'b','No tested SV survives conditional correction')
    q=sv_all[(sv_all.scale=='raw')].copy(); q['minuslogp']=-np.log10(q.sv_p_conditional.clip(lower=1e-300)); q['label']=q.sv_id.str.replace('pp_chr','',regex=False)
    best=q.sort_values('minuslogp',ascending=False).groupby(['locus','sv_id']).head(1).sort_values('minuslogp')
    yy=np.arange(len(best)); ax.scatter(best.minuslogp,yy,s=25,c=[LOCUS_COLOR.get(x,C['grey']) for x in best.locus],marker='o',ec='white',lw=.4)
    ax.set_yticks(yy,[f"{r.locus} | {r.label}" for r in best.itertuples()]); ax.axvline(-math.log10(.00625),ls='--',lw=.7,color=C['muted']); ax.text(-math.log10(.00625),.98,'��=0.00625',transform=ax.get_xaxis_transform(),rotation=90,ha='right',va='top',fontsize=4.8,color=C['muted']); ax.set_xlabel('?log10(best conditional P)'); clean(ax,xgrid=True,ygrid=False)
    ax=fig.add_subplot(gs[1,0:2]); panel(ax,'c','P1L0136 haplotype support is strongest for raw-scale LMD')
    q=hap[hap.locus=='P1L0136'].copy(); order=[('BF','raw'),('BF','INT'),('LMD','raw'),('LMD','INT')]; vals=[]
    for t,s in order:
        z=q[(q.trait==t)&(q.scale==s)]
        if len(z): vals.append((t,s,float(z.p.iloc[0])))
    for i,(t,s,p) in enumerate(vals):
        col=C['vermillion'] if t=='LMD' else C['blue']; ax.scatter(-math.log10(p),i,s=34,c=col,marker='D' if s=='raw' else 'o',ec='black' if p<.00625 else 'white',lw=.5); ax.text(-math.log10(p)+.08,i,f"P={p:.4f}",va='center',fontsize=5)
    ax.axvline(-math.log10(.00625),ls='--',lw=.7,color=C['muted']); ax.set_yticks(range(len(vals)),[f"{t} | {s}" for t,s,_ in vals]); ax.set_ylim(len(vals)-.5,-.5); ax.set_xlabel('?log10(P)'); clean(ax,xgrid=True,ygrid=False)
    ax=fig.add_subplot(gs[1,2]); panel(ax,'d','Prespecified validation evidence')
    rows=['APBB3 deletion','Other CV-passing SVs','P1L0136 haplotype']; cols=['Imputation','Regulatory','Marginal','Conditional','Haplotype']; mat=np.array([[2,2,0,0,0],[2,1,0,0,0],[2,1,1,0,2]])
    draw_matrix(ax,mat,rows,cols,cmap=LinearSegmentedColormap.from_list('m',[C['white'],'#F2D6B1',C['orange']]))
    ax.set_xticklabels(cols, rotation=35, ha='right')
    return save(fig,'Figure_S5_SV_haplotype_validation_CNS',True)


def make_s6() -> Path:
    fig,ax=plt.subplots(figsize=(7.2,5.0),constrained_layout=True); panel(ax,'a','Strong PigGTEx molecular colocalizations across selected loci')
    q=pd.concat([eqtl,sqtl],ignore_index=True); q=q[(q.strong_final==True)&(q.p12==1e-5)].copy()
    genes=['ABCD4','ALDH6A1','SNAPC3','SMAD3','APBB3']; q=q[q.gene_symbol.isin(genes)]
    q['column']=q.locus+' | '+q.trait+' | '+q.tissue+' | '+q.qtl_type
    columns=sorted(q.column.unique(),key=lambda s:(0 if s.startswith('P1L0136') else 1,s))
    for j,col in enumerate(columns):
        if col.startswith('P1L0136'): ax.axvspan(j-.5,j+.5,color=C['pale_red'],zorder=0)
    for i,gene in enumerate(genes):
        z=q[q.gene_symbol==gene]
        for _, r in z.iterrows():
            j=columns.index(r.column); marker='D' if r.qtl_type=='sQTL' else 'o'; edge='black' if gene=='ABCD4' and r.locus=='P1L0136' else 'white'
            ax.scatter(j,i,s=28+70*(r['PP.H4']-.8)/.2,c=r['PP.H4'],cmap='viridis',vmin=.8,vmax=1,marker=marker,ec=edge,lw=.55)
            if gene=='ABCD4' and r.locus=='P1L0136' and r.tissue=='Adipose' and r.qtl_type=='sQTL': ax.text(j,i,'*',ha='center',va='center',fontsize=5.2,color='white',fontweight='bold')
    short_trait={'BFT':'BFT','LMD':'LMD'}
    labels=[]
    for x in columns:
        loc,trait,tissue,qtype=x.split(' | ')
        labels.append(f"{loc}\n{short_trait.get(trait,trait)} �� {tissue}\n{qtype}")
    ax.set_xticks(range(len(columns)),labels,rotation=38,ha='right'); ax.set_yticks(range(len(genes)),genes); ax.set_xlim(-.6,len(columns)-.4); ax.set_ylim(len(genes)-.5,-.5); ax.tick_params(length=0)
    for spine in ax.spines.values(): spine.set_visible(False)
    ax.legend(handles=[Line2D([0],[0],marker='o',color='none',mfc=C['muted'],label='eQTL',markersize=5),Line2D([0],[0],marker='D',color='none',mfc=C['muted'],label='sQTL',markersize=5),Line2D([0],[0],marker='*',color='none',mfc=C['vermillion'],label='Focal ABCD4 event',markersize=6)],frameon=False,loc='upper right')
    sm=plt.cm.ScalarMappable(norm=Normalize(vmin=.8,vmax=1),cmap='viridis'); sm.set_array([])
    fig.colorbar(sm,ax=ax,fraction=.022,pad=.015,label='PP.H4')
    return save(fig,'Figure_S6_full_molQTL_landscape_CNS',True)


def merge_pdfs(paths: list[Path], output: Path) -> None:
    writer = PdfWriter()
    for path in paths:
        reader = PdfReader(str(path))
        for page in reader.pages:
            writer.add_page(page)
    with output.open("wb") as handle:
        writer.write(handle)


FIGURE_TITLES = {
    "Figure 1": "Local genetic correlation prioritizes an antagonistic adiposity�Cmuscularity locus on SSC7",
    "Figure 2": "Regional colocalization resolves into distinct LD components",
    "Figure 3": "Cross-population fine-mapping identifies recurrent SSC7 regions but breed-specific components",
    "Figure 4": "An independent skeletal cohort anchors P1L0136 to a 97.6-Mb vertebral-number component",
    "Figure 5": "Molecular-QTL convergence prioritizes a breed-stable ABCD4 splice-linked haplotype",
    "Supplementary Figure 1": "Local-correlation and colocalization results are robust to window and prior settings",
    "Supplementary Figure 2": "Selected loci show distinct integrated evidence profiles",
    "Supplementary Figure 3": "Four-breed fine-mapping resolves multiple number-of-ribs components",
    "Supplementary Figure 4": "The independent 439-pig skeletal analysis passes regional, conditional and allele audits",
    "Supplementary Figure 5": "Prespecified SV and haplotype tests define validation boundaries",
    "Supplementary Figure 6": "Strong PigGTEx molecular-QTL colocalizations concentrate at selected loci",
}


def write_qc_manifest(main_paths: list[Path], supp_paths: list[Path]) -> None:
    rows = []
    for group, paths in [("main", main_paths), ("supplementary", supp_paths)]:
        for p in paths:
            reader = PdfReader(str(p))
            rows.append({"group": group, "file": p.name, "pages": len(reader.pages), "bytes": p.stat().st_size, "status": "CREATED"})
    pd.DataFrame(rows).to_csv(OUT / "figure_file_manifest.tsv", sep="\t", index=False)
    with (OUT / "FIGURE_TITLES_AND_DESIGN_NOTES.md").open("w", encoding="utf-8") as handle:
        handle.write("# Revised figure titles\n\n")
        for key, value in FIGURE_TITLES.items():
            handle.write(f"- **{key}.** {value}.\n")
        handle.write("\n# Fixed visual grammar\n\n")
        handle.write("- P1L0136: vermillion; P1L0025: teal; other loci: neutral grey.\n")
        handle.write("- BFT: blue; LMD: vermillion; rib count: green; thoracolumbar count: magenta.\n")
        handle.write("- Star: focal skeletal marker; diamond: selected/discovery lead; outlined circle: conditional or molecular-QTL comparator.\n")
        handle.write("- Artwork is 183 mm wide, uses editable Type-42 fonts, and contains no embedded figure-level title.\n")


def main() -> None:
    main_paths = [make_fig1(), make_fig2(), make_fig3(), make_fig4(), make_fig5()]
    supp_paths = [make_s1(), make_s2(), make_s3(), make_s4(), make_s5(), make_s6()]
    merge_pdfs(main_paths, OUT / "Main_Figures_CNS_v3.pdf")
    merge_pdfs(supp_paths, OUT / "Supplementary_Figures_CNS_v3.pdf")
    write_qc_manifest(main_paths, supp_paths)
    print(f"CNS_FIGURE_REBUILD_COMPLETE={OUT}")


if __name__ == "__main__":
    main()



