#!/usr/bin/env python3
"""
CoverCress agile TEA — Guest/CABBI storytelling figures (MPSP + CI).

Canonical module name for local extract: ``band_plot`` (import this file as
``band_plot.py`` next to ``extract_UA_band.py``).

Storytelling figure set (only these)
------------------------------------
  Written by ``extract_UA_band.py`` (PNG + PDF each):
  (A) plot_hero_smooth → story_hero_lines_real_ua
      THREE facets (6k / 10k / 15k); ±half_window p25/p50/p75 + Gaussian;
      smooth median stroke + 25–75 band only (no 5th/95th / 0–100);
      MPSP [$·L-1]; market 1.82–2.43 $/L.
  (CI) plot_ci_smooth → story_ci_economic_allocation_smooth
      same recipe for economic-allocation CI;
      conventional jet-fuel band 85–95 g CO2 / MJ; faint 0–100 envelope OK.

  No binned hero_lines, cards, or CI companions in this module.

UA Excel discovery
------------------
Preferred pattern (same as other UA results):

  analysis/results/<ua_export>.xlsx

Search order when --excel is omitted:
  1. ./analysis/results/
  2. Project store roots: docs/../analysis/results, store/analysis/results
  3. Sibling mpsp-band-plot/out/ua_results_agile_band.xlsx (template)
  4. Common cwd relatives

Pass --excel explicitly once UA_band finishes, e.g.:
  python plot_storytelling.py --excel analysis/results/ua_band.xlsx

Expected ua_summary columns
---------------------------
  acres_cc, operating_days_cc, operating_days_soy,
  flow_cc_kg_h (optional), flow_cc_kg_h_at_60d (optional),
  mpsp_p05, mpsp_p25, mpsp_median, mpsp_p75, mpsp_p95,
  ci_p05, ci_p25, ci_median, ci_p75, ci_p95 (optional),
  source  (ANALYSIS_UA | BIOSTEAM_UA | DEMO_PLACEHOLDER | FILL_FROM_BIOSTEAM_UA)

Filters
-------
  CoverCress days ∈ {60,80,…,200}
  Soy days       ∈ {60,80,…,200}   (same grid — not CC-only)
  Acre / flow bands 6k / 10k / 15k ≈ 2548–6370 kg·h-1 @ 60 d

DEMO
----
If real UA percentiles are missing, DEMO synthetic MPSP (+ CI) is used and
every figure is labeled DEMO. Never invents BioSTEAM numbers as real TEA.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import numpy as np
import pandas as pd
from matplotlib import font_manager
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import AutoMinorLocator

HERE = Path(__file__).resolve().parent
STORE_ROOT = HERE.parent.parent  # .../docs/storytelling-plots → store root
BAND_DIR = HERE.parent / "mpsp-band-plot"
DEFAULT_OUT_DIR = HERE / "out"

# Candidate UA workbook names under analysis/results/
UA_NAME_CANDIDATES = (
    "ua_results_agile_band.xlsx",
    "ua_band.xlsx",
    "analysis_ua.xlsx",
    "ua_results.xlsx",
    "results_ua.xlsx",
    "Uncertainty_analysis_agile.xlsx",
)

CABBI_COLORS = {
    "blue_light": "#b2e0e5",
    "blue": "#82cfd0",
    "teal": "#00a996",
    "teal_green": "#1a8476",
    "green_soft": "#3ba459",
    "green_dirty": "#8ead3e",
    "green": "#007f3d",
    "yellow": "#ffdd50",
    "orange": "#fcb813",
    "grey": "#e1deda",
    "brown": "#98876e",
    "black": "#403a48",
}
BAND_PALETTE = [
    CABBI_COLORS["blue"],
    CABBI_COLORS["teal"],
    CABBI_COLORS["green"],
]

FONT_PT = 12
LABEL_PT = 14
NOTE_PT = 8
MAX_FIG_W_IN = 7.0  # Guest preference (single-panel / cards)
# Three readable facets need ~10–12 in; footer notes when over Guest 7 in.
FACET_FIG_W_IN = 11.0
MAX_FIG_H_IN = 10.0
# Shared 1×3 facet chrome — readable gaps (not ultra-tight); Guest white bg.
FACET_SUBPLOTS_ADJUST = dict(
    left=0.085, right=0.985, bottom=0.20, top=0.78, wspace=0.22
)
FACET_LEGEND_BBOX = (0.50, 0.915)
FACET_SUPTITLE_Y = 0.975
FACET_TITLE_PAD = 8
FACET_NOTE_Y = (0.055, 0.015)  # note_l1, note_l2 in figure coords
DEFAULT_N_NEIGHBORS = 15
DEFAULT_HALF_WINDOW = 18.0
DEFAULT_N_GRID = 250
DEFAULT_SMOOTH_SIGMA_DAYS = 6.0

HOURS_PER_DAY = 24.0
ACRE_BANDS = [6_000, 10_000, 15_000]
FLOW_AT_60D = [2_548.0, 4_246.875, 6_370.0]
DAY_GRID = [60, 80, 100, 120, 140, 160, 180, 200]  # CC and soy
# Hero A holds soy days fixed (note only — not facets)
HERO_A_SOY_DAYS_DEFAULT = 200
SOY_NAMEPLATE_KG_H = 62_000.0
YIELD_MID = FLOW_AT_60D[0] * 60.0 * HOURS_PER_DAY / ACRE_BANDS[0]

# UA workbooks store MPSP in $/gal; hero A plots $/L
GAL_TO_L = 3.785411784  # L per US gallon

# User market MPSP band [$·L-1] (2026-12-03): market_L_range = (1.82, 2.43).
# Override with --market-low / --market-high.
DEFAULT_MARKET_LOW_L = 1.82
DEFAULT_MARKET_HIGH_L = 2.43
MARKET_BAND_LABEL = "user"
# Conventional jet-fuel CI reference band [g CO2 / MJ] (Guest storytelling).
# Override with --jet-ci-low / --jet-ci-high. Never smoothed (like market band).
DEFAULT_JET_CI_LOW = 85.0
DEFAULT_JET_CI_HIGH = 95.0
JET_CI_BAND_LABEL = "conventional jet"
# Gaussian smooth along CoverCress-day bin index (per acreage series).
# Market band stays flat — never smoothed. Override with --smooth-sigma.
DEFAULT_SMOOTH_SIGMA = 1.25

MPSP_PCT = ["mpsp_p05", "mpsp_p25", "mpsp_median", "mpsp_p75", "mpsp_p95"]
CI_PCT = ["ci_p05", "ci_p25", "ci_median", "ci_p75", "ci_p95"]
# Primary storytelling CI metric: economic allocation (Raw data col 102).
DEFAULT_CI_COL = "ci_economic"
CI_YLABEL = "CI [g CO2 / MJ]"
REAL_SOURCE_TOKENS = ("ANALYSIS_UA", "BIOSTEAM_UA", "REAL_UA", "TEA_UA")
# Reference (60-d) flow window for acreage bands — NOT day-dependent flow.
# Day-dependent flow at fixed acres spans ~764–6370 kg·h-1 across days 200→60.
FLOW_WINDOW_LO = 2_400.0
FLOW_WINDOW_HI = 6_500.0
MAX_PLOT_ROWS_WARN = 5_000


def mpsp_gal_to_l(value: float | np.ndarray | pd.Series) -> float | np.ndarray | pd.Series:
    """Convert MPSP from $/gal to $/L (divide by GAL_TO_L = 3.785411784)."""
    return value / GAL_TO_L


def _plain_fig_text(s: str) -> str:
    """Escape $ so matplotlib mathtext does not eat underscores (e.g. market_L_range)."""
    return str(s).replace("$", r"\$")


def gaussian_smooth_1d(
    y: np.ndarray | pd.Series,
    sigma: float = DEFAULT_SMOOTH_SIGMA,
) -> np.ndarray:
    """
    Gaussian-filter a 1-D series along index (bin index or dense-grid index).

    NaNs: linearly interpolate finite neighbors before filtering, then remask
    original NaN positions. sigma ≤ 0 returns the input as float array.
    Applied per acreage series — never across panels.
    """
    arr = np.asarray(y, dtype=float).copy()
    if arr.size == 0 or not np.isfinite(sigma) or float(sigma) <= 0:
        return arr
    finite = np.isfinite(arr)
    if finite.sum() == 0:
        return arr
    if finite.sum() == 1:
        return arr
    idx = np.arange(arr.size, dtype=float)
    filled = arr.copy()
    filled[~finite] = np.interp(idx[~finite], idx[finite], arr[finite])
    try:
        from scipy.ndimage import gaussian_filter1d
    except ImportError as exc:  # pragma: no cover
        raise ImportError(
            "scipy is required for Gaussian storytelling smoothing "
            "(pip install scipy)"
        ) from exc
    smoothed = gaussian_filter1d(filled, sigma=float(sigma), mode="nearest")
    smoothed[~finite] = np.nan
    return smoothed


# Alias matching the user's local band_plot helper name
_gaussian_smooth_1d = gaussian_smooth_1d


def _smooth_percentiles_on_grid(
    days: np.ndarray,
    values: np.ndarray,
    *,
    n_neighbors: int = DEFAULT_N_NEIGHBORS,
    half_window: float | None = DEFAULT_HALF_WINDOW,
    n_grid: int = DEFAULT_N_GRID,
    smooth_sigma_days: float = DEFAULT_SMOOTH_SIGMA_DAYS,
    percentiles: tuple[int, ...] = (0, 25, 50, 75, 100),
) -> tuple[np.ndarray, dict[int, np.ndarray]]:
    """
    Rolling-window percentiles on a dense CoverCress-day grid, then Gaussian
    smooth along the day axis (σ in days → bin σ). Per acreage panel only.

    Default percentiles are 0 / 25 / 50 / 75 / 100 (min / IQR / median / max).
    At each grid day ``x``, samples with ``|day − x| ≤ half_window`` are used
    (fallback to ``n_neighbors`` nearest if the window is thin).
    """
    days = np.asarray(days, dtype=float)
    values = np.asarray(values, dtype=float)
    ok = np.isfinite(days) & np.isfinite(values)
    days, values = days[ok], values[ok]
    if days.size == 0:
        x = np.linspace(min(DAY_GRID), max(DAY_GRID), max(n_grid, 2))
        return x, {p: np.full(x.size, np.nan) for p in percentiles}

    d_lo, d_hi = float(np.min(days)), float(np.max(days))
    if d_hi <= d_lo:
        d_hi = d_lo + 1.0
    x = np.linspace(d_lo, d_hi, max(int(n_grid), 2))
    pct_raw: dict[int, np.ndarray] = {p: np.full(x.size, np.nan) for p in percentiles}
    min_need = max(3, int(n_neighbors) // 3)

    for i, xi in enumerate(x):
        if half_window is not None and float(half_window) > 0:
            mask = np.abs(days - xi) <= float(half_window)
            sel = values[mask]
            if sel.size < min_need:
                idx = np.argsort(np.abs(days - xi))[: max(int(n_neighbors), 1)]
                sel = values[idx]
        else:
            idx = np.argsort(np.abs(days - xi))[: max(int(n_neighbors), 1)]
            sel = values[idx]
        if sel.size == 0:
            continue
        for p in percentiles:
            pct_raw[p][i] = float(np.percentile(sel, p))

    if float(smooth_sigma_days) > 0 and x.size > 1:
        dx = (d_hi - d_lo) / (x.size - 1)
        sigma_bins = float(smooth_sigma_days) / max(dx, 1e-9)
        for p in percentiles:
            pct_raw[p] = _gaussian_smooth_1d(pct_raw[p], sigma_bins)
    return x, pct_raw


def _facet_figsize(n_panels: int) -> tuple[float, float]:
    """Readable 1×N facets; may exceed Guest 7 in width for n≥3."""
    fig_w = min(FACET_FIG_W_IN, 3.5 * n_panels + 1.2)
    fig_h = min(MAX_FIG_H_IN, 5.0)
    return fig_w, fig_h


def _apply_facet_layout(fig: plt.Figure) -> None:
    """Shared 1×3 margins / wspace (MPSP + CI heroes); room for titles + notes."""
    fig.patch.set_facecolor("white")
    fig.subplots_adjust(**FACET_SUBPLOTS_ADJUST)


def _facet_style_legend(
    fig: plt.Figure,
    *,
    ref_band_label: str,
    ref_lo: float,
    ref_hi: float,
    ref_unit: str,
) -> None:
    """
    Guest-readable legend: what the stroke + ribbon mean (+ reference band).

    Acreage is carried by panel titles (1×3 facets), so the legend explains
    the series geometry rather than repeating 6k/10k/15k.
    """
    if ref_unit.endswith("-1") or "·" in ref_unit:
        band_txt = f"{ref_band_label} [{ref_lo:.2f}–{ref_hi:.2f} {ref_unit}]"
    else:
        band_txt = f"{ref_band_label} [{ref_lo:.0f}–{ref_hi:.0f} {ref_unit}]"
    handles = [
        Line2D(
            [0], [0],
            color=CABBI_COLORS["black"],
            lw=2.2,
            solid_capstyle="round",
            label="median",
        ),
        Patch(
            facecolor=CABBI_COLORS["teal"],
            alpha=0.35,
            edgecolor="none",
            label="25–75th percentile",
        ),
        Patch(
            facecolor=CABBI_COLORS["grey"],
            alpha=0.45,
            edgecolor=CABBI_COLORS["brown"],
            linewidth=1.0,
            linestyle="--",
            label=band_txt,
        ),
    ]
    fig.legend(
        handles=handles,
        loc="upper center",
        bbox_to_anchor=FACET_LEGEND_BBOX,
        ncol=3,
        frameon=False,
        fontsize=FONT_PT,
    )


def _width_over_guest_note(fig_w: float) -> str:
    if fig_w > MAX_FIG_W_IN + 1e-6:
        return (
            f" figure width {fig_w:.1f} in (> Guest max {MAX_FIG_W_IN:.0f} in) "
            "for readable three-panel facets."
        )
    return ""


# ---------------------------------------------------------------------------
# Style
# ---------------------------------------------------------------------------

def _ensure_arial() -> None:
    registered = False
    for path in font_manager.findSystemFonts():
        name = Path(path).name.lower()
        if name in {"arial.ttf", "arial.ttc", "arialmt.ttf"}:
            try:
                font_manager.fontManager.addfont(path)
                registered = True
            except (RuntimeError, OSError, ValueError):
                pass
            break
    if not registered:
        lib = Path("/usr/share/fonts/truetype/liberation/LiberationSans-Regular.ttf")
        if lib.exists():
            try:
                font_manager.fontManager.addfont(str(lib))
            except (RuntimeError, OSError, ValueError):
                pass
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "Arial MT", "Liberation Sans"],
            "font.size": FONT_PT,
            "axes.labelsize": LABEL_PT,
            "axes.titlesize": LABEL_PT,
            "xtick.labelsize": FONT_PT,
            "ytick.labelsize": FONT_PT,
            "legend.fontsize": FONT_PT,
            "axes.unicode_minus": False,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )


def _style_axes(ax: plt.Axes) -> None:
    ax.xaxis.set_minor_locator(AutoMinorLocator(5))
    ax.yaxis.set_minor_locator(AutoMinorLocator(5))
    ax.tick_params(axis="x", which="major", direction="inout", length=7, width=1.0, labelsize=FONT_PT)
    ax.tick_params(axis="x", which="minor", direction="inout", length=4, width=0.8)
    ax.tick_params(axis="y", which="major", direction="inout", length=7, width=1.0, labelsize=FONT_PT)
    ax.tick_params(axis="y", which="minor", direction="inout", length=4, width=0.8)
    sec_x = ax.secondary_xaxis("top")
    sec_y = ax.secondary_yaxis("right")
    sec_x.xaxis.set_major_locator(ax.xaxis.get_major_locator())
    sec_x.xaxis.set_minor_locator(ax.xaxis.get_minor_locator())
    sec_y.yaxis.set_major_locator(ax.yaxis.get_major_locator())
    sec_y.yaxis.set_minor_locator(ax.yaxis.get_minor_locator())
    sec_x.tick_params(axis="x", which="major", direction="in", length=7, width=1.0, labeltop=False)
    sec_x.tick_params(axis="x", which="minor", direction="in", length=4, width=0.8, labeltop=False)
    sec_y.tick_params(axis="y", which="major", direction="in", length=7, width=1.0, labelright=False)
    sec_y.tick_params(axis="y", which="minor", direction="in", length=4, width=0.8, labelright=False)
    for spine in ax.spines.values():
        spine.set_color(CABBI_COLORS["black"])
        spine.set_linewidth(1.0)
    # Bold axis tick numbers (x and y)
    for lab in ax.get_xticklabels() + ax.get_yticklabels():
        lab.set_fontweight("bold")


def _plot_median_stroke(
    ax: plt.Axes,
    x: np.ndarray,
    y: np.ndarray,
    *,
    color: str,
    label: str | None = None,
    linewidth: float = 2.2,
    zorder: int = 10,
    show_markers: bool = False,
    markersize: float = 4.0,
    max_markers: int | None = 12,
):
    """
    Continuous smooth median polyline (primary smooth-hero look).

    Optional sparse markers via ``show_markers`` (off by default for a clean
    continuous curve).
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    (line,) = ax.plot(
        x,
        y,
        color=color,
        lw=linewidth,
        solid_capstyle="round",
        solid_joinstyle="round",
        label=label,
        zorder=zorder,
    )
    if show_markers and x.size:
        xm, ym = x, y
        if max_markers is not None and xm.size > int(max_markers):
            idx = np.linspace(0, xm.size - 1, num=int(max_markers), dtype=int)
            xm, ym = xm[idx], ym[idx]
        ax.scatter(
            xm,
            ym,
            s=float(markersize) ** 2,
            c=color,
            marker="o",
            edgecolors=CABBI_COLORS["black"],
            linewidths=0.35,
            zorder=zorder + 1,
        )
    return line


# ---------------------------------------------------------------------------
# Path discovery
# ---------------------------------------------------------------------------

def _analysis_results_dirs() -> list[Path]:
    """Common analysis/results locations (Project store + cwd relatives)."""
    cwd = Path.cwd()
    candidates = [
        cwd / "analysis" / "results",
        HERE / "analysis" / "results",
        STORE_ROOT / "analysis" / "results",
        HERE.parent / "analysis" / "results",  # docs/analysis/results
        BAND_DIR / "analysis" / "results",
        Path("/agent/analysis/results"),
        Path.home() / "analysis" / "results",
    ]
    # Also scan store for any analysis/results directory
    for root in (STORE_ROOT, Path("/agent"), cwd):
        if not root.exists():
            continue
        try:
            for p in root.rglob("analysis/results"):
                if p.is_dir():
                    candidates.append(p)
        except (OSError, PermissionError):
            pass
    # dedupe preserving order
    seen: set[Path] = set()
    out: list[Path] = []
    for c in candidates:
        try:
            key = c.resolve() if c.exists() else c
        except OSError:
            key = c
        if key not in seen:
            seen.add(key)
            out.append(c)
    return out


def find_ua_excel(explicit: Path | None = None) -> Path | None:
    """
    Resolve UA workbook path.

    If ``explicit`` is given and exists, use it. Otherwise search
    analysis/results/ then fall back to the mpsp-band-plot template.
    """
    if explicit is not None:
        p = Path(explicit)
        if p.exists():
            return p
        # still return so caller can error clearly
        return p

    hits: list[Path] = []
    for d in _analysis_results_dirs():
        if not d.is_dir():
            continue
        for name in UA_NAME_CANDIDATES:
            cand = d / name
            if cand.is_file():
                hits.append(cand)
        # any xlsx mentioning ua / mpsp / agile
        for cand in sorted(d.glob("*.xlsx")):
            low = cand.name.lower()
            if any(k in low for k in ("ua", "mpsp", "agile", "uncertainty")):
                if cand not in hits:
                    hits.append(cand)

    if hits:
        return hits[0]

    template = BAND_DIR / "out" / "ua_results_agile_band.xlsx"
    if template.is_file():
        return template
    return None


# ---------------------------------------------------------------------------
# Data helpers
# ---------------------------------------------------------------------------

def _source_is_real(val: object) -> bool:
    s = str(val if val is not None else "").strip().upper()
    return any(tok in s for tok in REAL_SOURCE_TOKENS)


def _source_is_demo(val: object) -> bool:
    s = str(val if val is not None else "").strip().upper()
    return "DEMO" in s or s in {
        "", "NAN", "NONE", "FILL_FROM_BIOSTEAM_UA", "FILL_FROM",
    }


def flow_kg_h(acres: float, days: float, yield_mid: float = YIELD_MID) -> float:
    return (acres * yield_mid) / (days * HOURS_PER_DAY)


# Expected day-dependent flow span for story bands (6k@200d … 15k@60d)
DAY_DEPENDENT_FLOW_LO = flow_kg_h(ACRE_BANDS[0], 200)  # ≈ 764 kg·h-1
DAY_DEPENDENT_FLOW_HI = FLOW_AT_60D[-1]  # ≈ 6370 kg·h-1


def map_acres_to_band(acres: float) -> int:
    return int(min(ACRE_BANDS, key=lambda a: abs(a - acres)))


def map_flow60_to_band(flow60: float) -> int:
    """Map a 60-d *reference* flow to nearest acreage band (not day-dependent flow)."""
    idx = int(np.argmin([abs(flow60 - f) for f in FLOW_AT_60D]))
    return ACRE_BANDS[idx]


def _infer_flow60_from_row(flow: float, days_cc: float) -> float:
    """
    Recover 60-d reference flow from a day-dependent rate.

    Day-dependent flow falls as days rise (fixed annual seed). Using the
    2548–6370 window on day-dependent values incorrectly drops 160–200 d
    rows (~764–1911 kg·h-1) and emptied hero A (IndexError). Always convert
    back to a 60-d reference before banding / windowing.
    """
    if not np.isfinite(flow) or not np.isfinite(days_cc) or days_cc <= 0:
        return np.nan
    return float(flow) * float(days_cc) / 60.0


def aggregate_to_story_grid(df: pd.DataFrame) -> pd.DataFrame:
    """
    Collapse dense UA / Monte Carlo rows onto acreage band × day grid.

    Takes median of percentile columns when duplicates exist (safe for
    764–6370 kg·h-1 day-dependent clouds mapped onto 6k/10k/15k).
    """
    if df.empty:
        return df
    keys = ["acres_cc", "operating_days_cc", "operating_days_soy"]
    for k in keys:
        if k not in df.columns:
            raise ValueError(f"aggregate_to_story_grid missing {k}")

    num_cols = [
        c for c in (
            MPSP_PCT + CI_PCT + ["flow_cc_kg_h", "flow_cc_kg_h_at_60d", "n_samples"]
        )
        if c in df.columns
    ]
    if not num_cols:
        grouped = df[keys].drop_duplicates().copy()
    else:
        grouped = df.groupby(keys, as_index=False)[num_cols].median(numeric_only=True)

    band_to_flow = dict(zip(ACRE_BANDS, FLOW_AT_60D))
    grouped["flow_cc_kg_h_at_60d"] = grouped["acres_cc"].map(band_to_flow)
    grouped["flow_cc_kg_h"] = [
        flow_kg_h(a, d)
        for a, d in zip(grouped["acres_cc"], grouped["operating_days_cc"])
    ]
    grouped["band_short"] = grouped["acres_cc"].map(lambda a: f"{int(a) // 1000}k acres")
    grouped["band_label"] = [
        f"{int(a) // 1000}k acres (~{f:,.0f} kg/h @ {int(d)}d)"
        for a, f, d in zip(
            grouped["acres_cc"], grouped["flow_cc_kg_h"], grouped["operating_days_cc"]
        )
    ]
    if "source" in df.columns:
        def _pick_source(s: pd.Series) -> object:
            for x in s:
                if _source_is_real(x):
                    return x
            return s.iloc[0]

        src = df.groupby(keys, as_index=False)["source"].agg(_pick_source)
        grouped = grouped.drop(columns=["source"], errors="ignore").merge(
            src, on=keys, how="left"
        )
    return grouped.sort_values(keys).reset_index(drop=True)


def _normalize_columns(df: pd.DataFrame) -> pd.DataFrame:
    df = df.copy()
    df.columns = [str(c).strip() for c in df.columns]
    df = df.rename(columns={c: c.lower().strip() for c in df.columns})
    aliases = {
        "days_cc": "operating_days_cc",
        "days_soy": "operating_days_soy",
        "operating_days": "operating_days_cc",
        "acres": "acres_cc",
        "p05": "mpsp_p05",
        "p25": "mpsp_p25",
        "p50": "mpsp_median",
        "median": "mpsp_median",
        "p75": "mpsp_p75",
        "p95": "mpsp_p95",
        "flow_cc": "flow_cc_kg_h",
        "flow": "flow_cc_kg_h",
    }
    return df.rename(columns={k: v for k, v in aliases.items() if k in df.columns})


def _read_ua_summary(path: Path, sheet: str | None = None) -> pd.DataFrame:
    xl = pd.ExcelFile(path)
    if sheet:
        return pd.read_excel(path, sheet_name=sheet)
    for name in xl.sheet_names:
        low = name.lower().replace(" ", "_")
        if low in {"ua_summary", "analysis_ua", "mpsp_percentiles", "percentiles"}:
            return pd.read_excel(path, sheet_name=name)
    return pd.read_excel(path, sheet_name=xl.sheet_names[0])


def demo_mpsp_distribution(
    acres: float,
    days_cc: float,
    days_soy: float,
    flow_mid_kg_h: float,
    n: int = 400,
    rng: np.random.Generator | None = None,
) -> np.ndarray:
    rng = rng or np.random.default_rng(42)
    util_penalty = (SOY_NAMEPLATE_KG_H / max(flow_mid_kg_h, 1.0)) ** 0.35
    calendar = max(days_cc + days_soy, 1.0)
    cc_share = days_cc / calendar
    soy_short = max(0.0, (200.0 - days_soy) / 200.0)
    median = (
        2.40
        + 1.15 * cc_share * util_penalty
        + 0.55 * soy_short
        + 0.004 * max(days_cc - 60.0, 0.0)
    )
    sigma = 0.18 + 0.12 * cc_share * (util_penalty / 3.0)
    return np.clip(rng.normal(loc=median, scale=sigma, size=n), 0.5, None)


def demo_ci_distribution(
    acres: float,
    days_cc: float,
    days_soy: float,
    flow_mid_kg_h: float,
    n: int = 400,
    rng: np.random.Generator | None = None,
) -> np.ndarray:
    """Layout-only CI [g CO2e·MJ-1] — not GREET/BioSTEAM."""
    rng = rng or np.random.default_rng(43)
    flow_factor = np.clip(flow_mid_kg_h / FLOW_AT_60D[-1], 0.2, 1.2)
    calendar = max(days_cc + days_soy, 1.0)
    cc_share = days_cc / calendar
    median = 48.0 - 6.0 * flow_factor + 4.0 * cc_share
    sigma = 2.2 + 1.5 * (1.0 - flow_factor)
    return np.clip(rng.normal(loc=median, scale=sigma, size=n), 5.0, None)


def _pct_dict(samples: np.ndarray, prefix: str) -> dict[str, float]:
    return {
        f"{prefix}_p05": float(np.percentile(samples, 5)),
        f"{prefix}_p25": float(np.percentile(samples, 25)),
        f"{prefix}_median": float(np.percentile(samples, 50)),
        f"{prefix}_p75": float(np.percentile(samples, 75)),
        f"{prefix}_p95": float(np.percentile(samples, 95)),
    }


def build_demo_summary(n_samples: int = 400, seed: int = 42) -> pd.DataFrame:
    """Full DEMO grid: acres × CC days × soy days (both day axes 60–200)."""
    rng = np.random.default_rng(seed)
    rows = []
    for acres, flow60 in zip(ACRE_BANDS, FLOW_AT_60D):
        for d_soy in DAY_GRID:
            for d_cc in DAY_GRID:
                flow = flow_kg_h(acres, d_cc)
                mpsp = demo_mpsp_distribution(acres, d_cc, d_soy, flow, n=n_samples, rng=rng)
                ci = demo_ci_distribution(acres, d_cc, d_soy, flow, n=n_samples, rng=rng)
                rows.append(
                    {
                        "acres_cc": acres,
                        "operating_days_cc": d_cc,
                        "operating_days_soy": d_soy,
                        "flow_cc_kg_h": flow,
                        "flow_cc_kg_h_at_60d": flow60,
                        "band_label": f"{acres // 1000}k acres (~{flow:,.0f} kg/h @ {d_cc}d)",
                        "source": "DEMO_PLACEHOLDER",
                        **_pct_dict(mpsp, "mpsp"),
                        **_pct_dict(ci, "ci"),
                        "n_samples": n_samples,
                        "notes": "DEMO layout only — not BioSTEAM TEA/LCA",
                    }
                )
    return pd.DataFrame(rows)


def summary_has_metric(df: pd.DataFrame, prefix: str) -> bool:
    cols = MPSP_PCT if prefix == "mpsp" else CI_PCT
    if not all(c in df.columns for c in cols):
        return False
    return not df[list(cols)].isna().all().all()


def _apply_story_filters(
    df: pd.DataFrame,
    *,
    soy_days: list[int] | None = None,
) -> pd.DataFrame:
    """
    Filter to CoverCress/soy day grids and map onto 6k/10k/15k bands.

    Important: the ~2548–6370 kg·h-1 window applies to **60-d reference**
    flow (acreage bands). Day-dependent flow legitimately spans ~764–6370
    across operating days 200→60 — never drop rows for low day-dependent flow.
    Dense clouds are aggregated onto the story grid before return.
    """
    out = df.copy()
    out["operating_days_cc"] = pd.to_numeric(out["operating_days_cc"], errors="coerce")
    # Snap continuous days onto nearest story-grid node (dense 60..200 safe)
    out["operating_days_cc"] = out["operating_days_cc"].map(
        lambda d: min(DAY_GRID, key=lambda g: abs(g - d)) if pd.notna(d) else np.nan
    )
    out = out[out["operating_days_cc"].isin(DAY_GRID)].copy()

    if "operating_days_soy" in out.columns:
        out["operating_days_soy"] = pd.to_numeric(out["operating_days_soy"], errors="coerce")
        out["operating_days_soy"] = out["operating_days_soy"].map(
            lambda d: min(DAY_GRID, key=lambda g: abs(g - d)) if pd.notna(d) else np.nan
        )
        out = out[out["operating_days_soy"].isin(DAY_GRID)].copy()
    else:
        out["operating_days_soy"] = 200

    if soy_days is not None:
        out = out[out["operating_days_soy"].isin(soy_days)].copy()

    # Resolve 60-d reference flow for banding — never treat day-dependent as @60d
    if "flow_cc_kg_h_at_60d" in out.columns and out["flow_cc_kg_h_at_60d"].notna().any():
        out["flow_cc_kg_h_at_60d"] = pd.to_numeric(out["flow_cc_kg_h_at_60d"], errors="coerce")
        # Heuristic: if "60d" values look like day-dependent (~764 at long days), recover
        suspect = (
            out["flow_cc_kg_h_at_60d"].notna()
            & (out["flow_cc_kg_h_at_60d"] < FLOW_WINDOW_LO)
            & (out["operating_days_cc"] > 60)
        )
        if suspect.any() and "flow_cc_kg_h" in out.columns:
            recovered = [
                _infer_flow60_from_row(f, d)
                for f, d in zip(out.loc[suspect, "flow_cc_kg_h"], out.loc[suspect, "operating_days_cc"])
            ]
            out.loc[suspect, "flow_cc_kg_h_at_60d"] = recovered
        out["acres_band"] = out["flow_cc_kg_h_at_60d"].map(map_flow60_to_band)
    elif "acres_cc" in out.columns and out["acres_cc"].notna().any():
        out["acres_cc"] = pd.to_numeric(out["acres_cc"], errors="coerce")
        out["acres_band"] = out["acres_cc"].map(map_acres_to_band)
    else:
        if "flow_cc_kg_h" not in out.columns:
            raise ValueError("Need acres_cc, flow_cc_kg_h_at_60d, or flow_cc_kg_h")
        flow = pd.to_numeric(out["flow_cc_kg_h"], errors="coerce")
        flow60 = [
            _infer_flow60_from_row(f, d)
            for f, d in zip(flow, out["operating_days_cc"])
        ]
        out["flow_cc_kg_h_at_60d"] = flow60
        out["acres_band"] = out["flow_cc_kg_h_at_60d"].map(map_flow60_to_band)

    out["acres_cc"] = out["acres_band"]
    band_to_flow = dict(zip(ACRE_BANDS, FLOW_AT_60D))
    out["flow_cc_kg_h_at_60d"] = out["acres_cc"].map(band_to_flow)

    # Window only on 60-d reference / acreage bands
    out = out[
        (out["flow_cc_kg_h_at_60d"] >= FLOW_WINDOW_LO)
        & (out["flow_cc_kg_h_at_60d"] <= FLOW_WINDOW_HI)
    ].copy()

    # Always recompute day-dependent flow from band acres × CC days (canonical)
    out["flow_cc_kg_h"] = [
        flow_kg_h(a, d) for a, d in zip(out["acres_cc"], out["operating_days_cc"])
    ]
    out["band_short"] = out["acres_cc"].map(lambda a: f"{int(a) // 1000}k acres")

    if len(out) > MAX_PLOT_ROWS_WARN:
        print(
            f"note: {len(out)} rows after band map — aggregating onto story grid "
            f"(day-dependent flow ~{DAY_DEPENDENT_FLOW_LO:.0f}–{DAY_DEPENDENT_FLOW_HI:.0f} kg·h-1 is OK)."
        )
    out = aggregate_to_story_grid(out)
    return out.sort_values(
        ["operating_days_soy", "acres_cc", "operating_days_cc"]
    ).reset_index(drop=True)


def load_and_filter_ua(
    path: Path | None,
    *,
    force_demo: bool = False,
    require_real: bool = False,
    soy_days: list[int] | None = None,
    sheet: str | None = None,
) -> tuple[pd.DataFrame, bool, str, Path | None]:
    """Return (df, is_demo, note, resolved_path)."""
    resolved = find_ua_excel(path) if not force_demo else None
    is_demo = False
    note = ""

    use_demo = force_demo or resolved is None or not Path(resolved).exists()

    if not use_demo:
        raw = _normalize_columns(_read_ua_summary(Path(resolved), sheet=sheet))
        if "operating_days_cc" not in raw.columns:
            raise ValueError(f"UA table missing operating_days_cc in {resolved}")
        has_mpsp = summary_has_metric(raw, "mpsp")
        real = (
            has_mpsp
            and "source" in raw.columns
            and raw["source"].map(_source_is_real).any()
            and not raw["source"].map(_source_is_demo).all()
        )
        empty_mpsp = (
            all(c in raw.columns for c in MPSP_PCT)
            and raw[MPSP_PCT].isna().all().all()
        ) or not has_mpsp

        if require_real and (empty_mpsp or not real):
            raise SystemExit(
                "Refusing DEMO storytelling plot (--require-real-ua). "
                f"Fill {resolved} with ANALYSIS_UA percentiles, or drop the flag."
            )

        if empty_mpsp:
            use_demo = True
            note = (
                f"DEMO synthetic MPSP/CI — {resolved} has empty percentiles. "
                "Replace with UA_band export under analysis/results/."
            )
        elif "source" in raw.columns and raw["source"].map(_source_is_demo).all():
            df = raw.copy()
            is_demo = True
            note = f"DEMO_PLACEHOLDER percentiles from {resolved} (not ANALYSIS_UA)."
            if not summary_has_metric(df, "ci"):
                df = _attach_demo_ci(df)
                note += " CI synthesized as DEMO."
            df = _apply_story_filters(df, soy_days=soy_days)
            return df, is_demo, note, resolved
        else:
            df = raw.copy()
            is_demo = False
            note = f"real UA metrics from {resolved}"
            df = _apply_story_filters(df, soy_days=soy_days)
            if df.empty:
                raise ValueError("No rows left after day/acre filters.")
            return df, is_demo, note, resolved

    df = build_demo_summary()
    is_demo = True
    if not note:
        if force_demo:
            note = "DEMO forced via --demo."
        elif resolved is None:
            note = (
                "DEMO — no UA Excel found under analysis/results/ "
                "(or --excel). Searched Project store + cwd."
            )
        else:
            note = f"DEMO — empty or missing metrics at {resolved}."
    df = _apply_story_filters(df, soy_days=soy_days)
    return df, is_demo, note, resolved


def _attach_demo_ci(df: pd.DataFrame, seed: int = 43) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    out = df.copy()
    for c in CI_PCT:
        out[c] = np.nan
    for i, r in out.iterrows():
        acres = float(r.get("acres_cc", ACRE_BANDS[0]))
        d_cc = float(r["operating_days_cc"])
        d_soy = float(r.get("operating_days_soy", 200))
        flow = (
            float(r["flow_cc_kg_h"])
            if pd.notna(r.get("flow_cc_kg_h"))
            else flow_kg_h(acres, d_cc)
        )
        for k, v in _pct_dict(demo_ci_distribution(acres, d_cc, d_soy, flow, rng=rng), "ci").items():
            out.at[i, k] = v
    return out


# ---------------------------------------------------------------------------
# Preferred: dense-grid rolling + Gaussian — THREE acreage facets (not overlay)
# ---------------------------------------------------------------------------

def plot_hero_smooth(
    samples: pd.DataFrame,
    out: Path,
    *,
    day_col: str = "operating_days_cc_raw",
    mpsp_col: str = "mpsp_L",
    acre_col: str = "acres_cc",
    n_neighbors: int = DEFAULT_N_NEIGHBORS,
    half_window: float | None = DEFAULT_HALF_WINDOW,
    n_grid: int = DEFAULT_N_GRID,
    smooth_sigma_days: float = DEFAULT_SMOOTH_SIGMA_DAYS,
    note: str = "",
    market_low: float = DEFAULT_MARKET_LOW_L,
    market_high: float = DEFAULT_MARKET_HIGH_L,
    market_is_placeholder: bool = False,
) -> Path:
    """
    Preferred hero: **three facet panels by acreage** (6k / 10k / 15k).

    Per panel: ±``half_window`` rolling MPSP percentiles (p25/p50/p75)
    on a dense CoverCress-day grid, then Gaussian smooth
    (``smooth_sigma_days``). Continuous smooth median stroke + 25–75th band
    only — no 0–100 / p5–p95 envelope. Market band unsmoothed on every panel.
    Not one overlaid panel with three acre lines.
    """
    _ensure_arial()
    if samples is None or samples.empty:
        raise ValueError("plot_hero_smooth: empty samples")
    need = {day_col, mpsp_col, acre_col}
    missing = need - set(samples.columns)
    if missing:
        raise ValueError(f"plot_hero_smooth missing columns: {sorted(missing)}")

    raw_acres = {
        map_acres_to_band(float(a)) for a in samples[acre_col].dropna().unique()
    }
    acre_levels = [a for a in ACRE_BANDS if a in raw_acres]
    if not acre_levels:
        raise ValueError("plot_hero_smooth: no 6k/10k/15k acreage bands in samples")

    colors = {a: BAND_PALETTE[i % len(BAND_PALETTE)] for i, a in enumerate(acre_levels)}
    lo, hi = float(market_low), float(market_high)
    if hi < lo:
        lo, hi = hi, lo

    n_panels = len(acre_levels)
    fig_w, fig_h = _facet_figsize(n_panels)
    fig, axes = plt.subplots(1, n_panels, figsize=(fig_w, fig_h), sharey=True)
    if n_panels == 1:
        axes = [axes]
    _apply_facet_layout(fig)

    series: dict[int, dict[str, np.ndarray]] = {}
    y_lo_data, y_hi_data = np.inf, -np.inf
    x_lo_all, x_hi_all = np.inf, -np.inf
    for acres in acre_levels:
        g = samples[samples[acre_col].map(lambda a: map_acres_to_band(float(a))) == acres]
        days = g[day_col].to_numpy(dtype=float)
        vals = g[mpsp_col].to_numpy(dtype=float)
        x, pct = _smooth_percentiles_on_grid(
            days, vals,
            n_neighbors=n_neighbors,
            half_window=half_window,
            n_grid=n_grid,
            smooth_sigma_days=smooth_sigma_days,
            percentiles=(25, 50, 75),
        )
        med, p25, p75 = pct[50], pct[25], pct[75]
        lo_b = np.minimum(p25, p75)
        hi_b = np.maximum(p25, p75)
        series[acres] = {
            "x": x, "median": med, "p25": lo_b, "p75": hi_b,
        }
        for arr in (lo_b, hi_b, med):
            if np.isfinite(arr).any():
                y_lo_data = min(y_lo_data, float(np.nanmin(arr)))
                y_hi_data = max(y_hi_data, float(np.nanmax(arr)))
        if x.size:
            x_lo_all = min(x_lo_all, float(np.nanmin(x)))
            x_hi_all = max(x_hi_all, float(np.nanmax(x)))

    if not np.isfinite(y_lo_data) or not np.isfinite(y_hi_data):
        y_lo_data, y_hi_data = lo, hi
    span = max(y_hi_data - y_lo_data, 0.2)
    y_lo = min(y_lo_data, lo) - 0.05 * span
    y_hi = max(y_hi_data, hi) + 0.12 * span
    if not np.isfinite(x_lo_all):
        x_lo_all, x_hi_all = float(min(DAY_GRID)), float(max(DAY_GRID))
    x_pad = 0.02 * max(x_hi_all - x_lo_all, 1.0)

    for ax, acres in zip(axes, acre_levels):
        c = colors[acres]
        short = f"{int(acres) // 1000}k acres"
        s = series[acres]
        ax.set_facecolor("white")
        ax.axhspan(lo, hi, color=CABBI_COLORS["grey"], alpha=0.45, zorder=0, lw=0)
        ax.axhline(lo, color=CABBI_COLORS["brown"], lw=1.0, ls="--", zorder=1)
        ax.axhline(hi, color=CABBI_COLORS["brown"], lw=1.0, ls="--", zorder=1)
        if s["x"].size:
            ax.fill_between(
                s["x"], s["p25"], s["p75"], color=c, alpha=0.30, lw=0, zorder=3
            )
            _plot_median_stroke(
                ax, s["x"], s["median"], color=c, label=short, show_markers=False,
            )
        ax.set_title(
            short, fontsize=LABEL_PT, pad=FACET_TITLE_PAD,
            color=CABBI_COLORS["black"], fontweight="bold",
        )
        ax.set_xlabel(
            "CoverCress operating days",
            fontsize=LABEL_PT, fontweight="bold",
        )
        ax.set_xlim(x_lo_all - x_pad, x_hi_all + x_pad)
        ax.set_ylim(y_lo, y_hi)
        ax.grid(True, which="major", color=CABBI_COLORS["grey"], alpha=0.55, lw=0.6)
        ax.set_axisbelow(True)
        _style_axes(ax)

    axes[-1].text(
        0.98, (lo + hi) / 2.0,
        "market\nband",
        transform=axes[-1].get_yaxis_transform(),
        fontsize=NOTE_PT, color=CABBI_COLORS["brown"],
        va="center", ha="right", zorder=15,
    )
    # Bold metric name; keep unit weight regular ($·L^{-1})
    axes[0].set_ylabel(
        r"$\mathbf{MPSP}$ [$\mathrm{\$}\!\cdot\!\mathrm{L}^{-1}$]",
        fontsize=LABEL_PT,
        labelpad=6,
    )

    _facet_style_legend(
        fig,
        ref_band_label="market",
        ref_lo=lo,
        ref_hi=hi,
        ref_unit="$·L-1",
    )

    fig.suptitle(
        "CoverCress MPSP by operating days (smooth median + 25–75th)",
        fontsize=LABEL_PT,
        fontweight="bold",
        y=FACET_SUPTITLE_Y,
        color=CABBI_COLORS["black"],
    )
    mkt_tag = (
        f"market band [{lo:.2f}–{hi:.2f} $·L-1] = {MARKET_BAND_LABEL} "
        f"(~{lo * GAL_TO_L:.2f}–{hi * GAL_TO_L:.2f} $/gal); not an official SAF market."
        if market_is_placeholder
        else (
            f"market band [{lo:.2f}–{hi:.2f} $·L-1] = user market_L_range "
            f"(~{lo * GAL_TO_L:.2f}–{hi * GAL_TO_L:.2f} $/gal)."
        )
    )
    note_l1 = (
        "three facet panels by acreage; ±half_window rolling + Gaussian; "
        "smooth median stroke + 25–75th band (no 0–100 envelope) "
        f"(n_neighbors={n_neighbors}, half_window={half_window}, "
        f"n_grid={n_grid}, σ_days={smooth_sigma_days})."
    )
    note_l2 = f"{mkt_tag}" + _width_over_guest_note(fig_w)
    if note:
        note_l2 += f" {note}"
    note_y1, note_y2 = FACET_NOTE_Y
    fig.text(
        0.54, note_y1, _plain_fig_text(note_l1),
        ha="center", va="bottom", fontsize=NOTE_PT, color=CABBI_COLORS["black"],
    )
    fig.text(
        0.54, note_y2, _plain_fig_text(note_l2),
        ha="center", va="bottom", fontsize=NOTE_PT, color=CABBI_COLORS["black"],
    )

    # Re-apply after layout so tick numbers stay bold through savefig
    fig.canvas.draw()
    for ax in axes:
        for lab in ax.get_xticklabels() + ax.get_yticklabels():
            lab.set_fontweight("bold")

    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=200, facecolor="white", edgecolor="none")
    fig.savefig(out.with_suffix(".pdf"), facecolor="white", edgecolor="none")
    plt.close(fig)
    return out


def plot_ci_smooth(
    samples: pd.DataFrame,
    out: Path,
    *,
    day_col: str = "operating_days_cc_raw",
    ci_col: str = DEFAULT_CI_COL,
    acre_col: str = "acres_cc",
    n_neighbors: int = DEFAULT_N_NEIGHBORS,
    half_window: float | None = DEFAULT_HALF_WINDOW,
    n_grid: int = DEFAULT_N_GRID,
    smooth_sigma_days: float = DEFAULT_SMOOTH_SIGMA_DAYS,
    note: str = "",
    jet_ci_low: float = DEFAULT_JET_CI_LOW,
    jet_ci_high: float = DEFAULT_JET_CI_HIGH,
    show_jet_band: bool = True,
) -> Path:
    """
    CI companion: **three facet panels by acreage** — same ±window rolling +
    Gaussian recipe as ``plot_hero_smooth`` (smooth median stroke + band).

    Default ``ci_col`` is economic-allocation CI (``ci_economic``). Draws a
    conventional-jet CI reference band (default 85–95 [g CO2 / MJ]) with
    axhspan + dashed edges, matching the MPSP market-band style.
    """
    _ensure_arial()
    if samples is None or samples.empty:
        raise ValueError("plot_ci_smooth: empty samples")
    need = {day_col, ci_col, acre_col}
    missing = need - set(samples.columns)
    if missing:
        raise ValueError(f"plot_ci_smooth missing columns: {sorted(missing)}")

    raw_acres = sorted({map_acres_to_band(float(a)) for a in samples[acre_col].dropna().unique()})
    acre_levels = [a for a in ACRE_BANDS if a in raw_acres]
    if not acre_levels:
        raise ValueError("plot_ci_smooth: no 6k/10k/15k acreage bands in samples")

    jet_lo, jet_hi = float(jet_ci_low), float(jet_ci_high)
    if jet_hi < jet_lo:
        jet_lo, jet_hi = jet_hi, jet_lo

    colors = {a: BAND_PALETTE[i % len(BAND_PALETTE)] for i, a in enumerate(acre_levels)}
    n_panels = len(acre_levels)
    fig_w, fig_h = _facet_figsize(n_panels)
    fig, axes = plt.subplots(1, n_panels, figsize=(fig_w, fig_h), sharey=True)
    if n_panels == 1:
        axes = [axes]
    _apply_facet_layout(fig)

    series: dict[int, dict[str, np.ndarray]] = {}
    y_lo_data, y_hi_data = np.inf, -np.inf
    x_lo_all, x_hi_all = np.inf, -np.inf
    for acres in acre_levels:
        g = samples[samples[acre_col].map(lambda a: map_acres_to_band(float(a))) == acres]
        days = g[day_col].to_numpy(dtype=float)
        vals = g[ci_col].to_numpy(dtype=float)
        x, pct = _smooth_percentiles_on_grid(
            days, vals,
            n_neighbors=n_neighbors,
            half_window=half_window,
            n_grid=n_grid,
            smooth_sigma_days=smooth_sigma_days,
            percentiles=(0, 25, 50, 75, 100),
        )
        med, p25, p75 = pct[50], pct[25], pct[75]
        p0, p100 = pct[0], pct[100]
        lo_b = np.minimum(p25, p75)
        hi_b = np.maximum(p25, p75)
        env_lo = np.minimum(p0, p100)
        env_hi = np.maximum(p0, p100)
        series[acres] = {
            "x": x, "median": med, "p25": lo_b, "p75": hi_b,
            "p0": env_lo, "p100": env_hi,
        }
        for arr in (lo_b, hi_b, med, env_lo, env_hi):
            if np.isfinite(arr).any():
                y_lo_data = min(y_lo_data, float(np.nanmin(arr)))
                y_hi_data = max(y_hi_data, float(np.nanmax(arr)))
        if x.size:
            x_lo_all = min(x_lo_all, float(np.nanmin(x)))
            x_hi_all = max(x_hi_all, float(np.nanmax(x)))

    if not np.isfinite(y_lo_data) or not np.isfinite(y_hi_data):
        y_lo_data, y_hi_data = 0.0, 1.0
    span = max(y_hi_data - y_lo_data, 1.0)
    y_lo = y_lo_data - 0.08 * span
    y_hi = y_hi_data + 0.12 * span
    if show_jet_band:
        y_lo = min(y_lo, jet_lo - 0.05 * max(jet_hi - jet_lo, 1.0))
        y_hi = max(y_hi, jet_hi + 0.08 * max(jet_hi - y_lo_data, 1.0))
    if not np.isfinite(x_lo_all):
        x_lo_all, x_hi_all = float(min(DAY_GRID)), float(max(DAY_GRID))
    x_pad = 0.02 * max(x_hi_all - x_lo_all, 1.0)

    for ax, acres in zip(axes, acre_levels):
        c = colors[acres]
        short = f"{int(acres) // 1000}k acres"
        s = series[acres]
        ax.set_facecolor("white")
        # Jet-fuel CI band (behind series) — NEVER smoothed
        if show_jet_band:
            ax.axhspan(jet_lo, jet_hi, color=CABBI_COLORS["grey"], alpha=0.45, zorder=0, lw=0)
            ax.axhline(jet_lo, color=CABBI_COLORS["brown"], lw=1.0, ls="--", zorder=1)
            ax.axhline(jet_hi, color=CABBI_COLORS["brown"], lw=1.0, ls="--", zorder=1)
        if s["x"].size:
            # CI keeps faint 0–100 envelope; MPSP hero does not.
            ax.fill_between(
                s["x"], s["p0"], s["p100"], color=c, alpha=0.10, lw=0, zorder=2
            )
            ax.fill_between(
                s["x"], s["p25"], s["p75"], color=c, alpha=0.30, lw=0, zorder=3
            )
            _plot_median_stroke(
                ax, s["x"], s["median"], color=c, label=short, show_markers=False,
            )
        ax.set_title(
            short, fontsize=LABEL_PT, pad=FACET_TITLE_PAD,
            color=CABBI_COLORS["black"], fontweight="bold",
        )
        ax.set_xlabel(
            "CoverCress operating days",
            fontsize=LABEL_PT, fontweight="bold",
        )
        ax.set_xlim(x_lo_all - x_pad, x_hi_all + x_pad)
        ax.set_ylim(y_lo, y_hi)
        ax.grid(True, which="major", color=CABBI_COLORS["grey"], alpha=0.55, lw=0.6)
        ax.set_axisbelow(True)
        _style_axes(ax)

    if show_jet_band:
        axes[-1].text(
            0.98, (jet_lo + jet_hi) / 2.0,
            "jet fuel\nCI",
            transform=axes[-1].get_yaxis_transform(),
            fontsize=NOTE_PT, color=CABBI_COLORS["brown"],
            va="center", ha="right", zorder=15,
        )

    # Bold metric name; keep unit weight regular (same pattern as MPSP ylabel)
    axes[0].set_ylabel(
        r"$\mathbf{CI}$ [$\mathrm{g\,CO_{2}\,/\,MJ}$]",
        fontsize=LABEL_PT,
        labelpad=6,
    )
    if show_jet_band:
        _facet_style_legend(
            fig,
            ref_band_label="jet fuel CI",
            ref_lo=jet_lo,
            ref_hi=jet_hi,
            ref_unit="g CO2 / MJ",
        )
    else:
        handles = [
            Line2D(
                [0], [0],
                color=CABBI_COLORS["black"],
                lw=2.2,
                solid_capstyle="round",
                label="median",
            ),
            Patch(
                facecolor=CABBI_COLORS["teal"],
                alpha=0.35,
                edgecolor="none",
                label="25–75th percentile",
            ),
        ]
        fig.legend(
            handles=handles,
            loc="upper center",
            bbox_to_anchor=FACET_LEGEND_BBOX,
            ncol=2,
            frameon=False,
            fontsize=FONT_PT,
        )
    fig.suptitle(
        "CI (economic allocation) by CoverCress operating days",
        fontsize=LABEL_PT,
        fontweight="bold",
        y=FACET_SUPTITLE_Y,
        color=CABBI_COLORS["black"],
    )
    jet_tag = (
        f"conventional jet CI band [{jet_lo:.0f}–{jet_hi:.0f} g CO2 / MJ] "
        f"({JET_CI_BAND_LABEL}); unsmoothed."
        if show_jet_band
        else "no jet-fuel CI band."
    )
    note_l1 = (
        "three facet panels by acreage; economic-allocation CI; "
        "±half_window rolling + Gaussian; "
        "smooth median stroke + 25–75th band (faint 0–100 envelope) "
        f"(n_neighbors={n_neighbors}, half_window={half_window}, "
        f"n_grid={n_grid}, σ_days={smooth_sigma_days})."
    )
    note_l2 = f"{jet_tag} " + (note or "") + _width_over_guest_note(fig_w)
    note_y1, note_y2 = FACET_NOTE_Y
    fig.text(0.54, note_y1, _plain_fig_text(note_l1), ha="center", va="bottom", fontsize=NOTE_PT)
    fig.text(0.54, note_y2, _plain_fig_text(note_l2), ha="center", va="bottom", fontsize=NOTE_PT)

    fig.canvas.draw()
    for ax in axes:
        for lab in ax.get_xticklabels() + ax.get_yticklabels():
            lab.set_fontweight("bold")

    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=200, facecolor="white", edgecolor="none")
    fig.savefig(out.with_suffix(".pdf"), facecolor="white", edgecolor="none")
    plt.close(fig)
    return out


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def _cli_guidance() -> None:
    """Print how to build the storytelling figure set (not via this library)."""
    extract = HERE / "extract_UA_band.py"
    print(
        "Storytelling figure set is smooth MPSP + smooth CI only.\n"
        f"Run: python3 {extract}\n"
        "  (Spyder: %runfile extract_UA_band.py — do not %runfile band_plot.py)\n"
        "Writes: story_hero_lines_real_ua.png/.pdf and "
        "story_ci_economic_allocation_smooth.png/.pdf\n"
        "Optional library flag: python3 band_plot.py --list-search-paths"
    )


def main(argv: list[str] | None = None) -> int:
    """
    Library CLI. Spyder ``%runfile band_plot.py`` (no flags) prints guidance
    and returns 0 — never argparse ``SystemExit: 2``.
    """
    argv = sys.argv[1:] if argv is None else list(argv)

    # No useful flags (Spyder %runfile / bare python band_plot.py): guide + exit 0.
    # Only invoke argparse when argv has dash flags so bad/empty runs stay quiet.
    if not any(a.startswith("-") for a in argv):
        _cli_guidance()
        return 0

    p = argparse.ArgumentParser(
        description=(
            "band_plot library CLI. Canonical storytelling figures "
            "(smooth MPSP + smooth CI) are written by extract_UA_band.py — "
            "this entrypoint does not emit the storytelling figure set."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p.add_argument(
        "--list-search-paths",
        action="store_true",
        help="Print analysis/results search paths and exit",
    )
    p.add_argument(
        "--excel",
        type=Path,
        default=None,
        help="Optional path used only with --list-search-paths resolution check",
    )
    args = p.parse_args(argv)

    if args.list_search_paths:
        print("UA search paths (analysis/results + fallbacks):")
        for d in _analysis_results_dirs():
            mark = "EXISTS" if d.is_dir() else "missing"
            print(f"  [{mark}] {d}")
        print(f"  fallback template: {BAND_DIR / 'out' / 'ua_results_agile_band.xlsx'}")
        found = find_ua_excel(args.excel)
        print(f"resolved: {found}")
        return 0

    _cli_guidance()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
