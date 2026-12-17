#!/usr/bin/env python3
"""
Extract CoverCress-day MPSP / CI from real BioSTEAM UA workbooks (6k / 10k / 15k)
and write the storytelling figure set via ``band_plot``:

  - story_hero_lines_real_ua.png/.pdf              (plot_hero_smooth)
  - story_ci_economic_allocation_smooth.png/.pdf   (plot_ci_smooth)

No binned companions, cards, overlays, or legacy aliases.

Local name the user runs: extract_UA_band (this file).
Requires ``band_plot.py`` beside this script (copy from Project store).

Primary CI storytelling uses **economic allocation** CI
(``CI economic allocation [g-CO2-eq/MJ]``, Raw data col 102) with a
conventional jet-fuel CI reference band at 85–95 [g CO2 / MJ].
"""

from __future__ import annotations

import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
STORE = HERE.parent.parent
OUT_DIR = HERE / "out"
MEDIA_DIR = STORE / "media" / "storytelling-plots"
# Local Spyder layout (user paste 2026-11-30 / 2026-12-03):
UA_BAND_INPUTS = HERE / "analyses" / "results" / "ua_band_inputs"
UA_BAND_PLOTS = HERE / "analyses" / "results" / "band_plots"
UA_DIR_FALLBACK = STORE / "artifacts" / "ua-results"
UA_RESULTS_DIR_NAME = "covercress_analysis_results_ua_band"

# Preferred 1000-sim full-evaluation workbooks under ua_band_inputs/
UA_FILES: dict[int, Path] = {
    6_000: (
        UA_BAND_INPUTS
        / "6k_1000_band"
        / "_covercress_agile_2026.11.30-11.55_1000sims_agile_1_full_evaluation.xlsx"
    ),
    10_000: (
        UA_BAND_INPUTS
        / "10_k_1000_band"
        / "_covercress_agile_2026.11.30-14.00_1000sims_agile_1_full_evaluation.xlsx"
    ),
    15_000: (
        UA_BAND_INPUTS
        / "15k_1000_band"
        / "_covercress_agile_2026.11.30-15.47_1000sims_agile_1_full_evaluation.xlsx"
    ),
}

# Acreage tokens used when exact filenames differ (path + name matching).
_ACRE_HINTS: dict[int, tuple[str, ...]] = {
    6_000: ("ua_6k", "6k_1000", "6k", "6000", "6_000"),
    10_000: ("ua_10k", "10_k_1000", "10k", "10_k", "10000", "10_000"),
    15_000: ("ua_15k", "15k_1000", "15k", "15000", "15_000"),
}
_UA_EXACT_FALLBACK: dict[int, str] = {
    6_000: "ua_6k.xlsx",
    10_000: "ua_10k.xlsx",
    15_000: "ua_15k.xlsx",
}
_UA_BAND_SUBDIRS: dict[int, str] = {
    6_000: "6k_1000_band",
    10_000: "10_k_1000_band",
    15_000: "15k_1000_band",
}

sys.path.insert(0, str(HERE))
from band_plot import (  # noqa: E402
    ACRE_BANDS,
    DAY_GRID,
    DEFAULT_JET_CI_HIGH,
    DEFAULT_JET_CI_LOW,
    DEFAULT_MARKET_HIGH_L,
    DEFAULT_MARKET_LOW_L,
    DEFAULT_HALF_WINDOW,
    DEFAULT_N_GRID,
    DEFAULT_N_NEIGHBORS,
    DEFAULT_SMOOTH_SIGMA_DAYS,
    FLOW_AT_60D,
    flow_kg_h,
    plot_ci_smooth,
    plot_hero_smooth,
)

# Raw-data column indices (Feature row = 1; samples from row 3)
COL_FLOW_CC = 1
COL_DAYS_CC = 3
COL_DAYS_SOY = 4
COL_MPSP_L = 83
COL_CI_HYBRID = 98  # retained for reference / mapping docs — NOT plotted
COL_CI_MASS = 100
COL_CI_ENERGY = 101
COL_CI_ECONOMIC = 102  # primary storytelling CI (plots use ci_economic)

PCTS = (5, 25, 50, 75, 95)
MIN_N_FOR_BAND = 3


def _best_acres_for_path(path: Path) -> int | None:
    """Acreage whose longest path/name hint matches ``path``, or None."""
    text = f"{path.parent.name}/{path.name}".lower().replace(" ", "")
    best_len = -1
    best_acres: int | None = None
    for acres, hints in _ACRE_HINTS.items():
        for h in hints:
            if h in text and len(h) > best_len:
                best_len = len(h)
                best_acres = acres
                break  # hints are ordered specific → general
    return best_acres


def _path_matches_acres(path: Path, acres: int) -> bool:
    """True if this path's strongest acreage token is ``acres``."""
    return _best_acres_for_path(path) == acres


def _rank_workbook(path: Path) -> tuple[int, int, str]:
    """
    Sort key for workbook candidates (lower is better).
    Prefer 1000-sim full-evaluation names, then ua_{6k,10k,15k}.xlsx, then any xlsx.
    """
    name = path.name.lower()
    if "1000sims" in name and "full_evaluation" in name:
        tier = 0
    elif "1000sims" in name:
        tier = 1
    elif name in {n.lower() for n in _UA_EXACT_FALLBACK.values()}:
        tier = 2
    elif "full_evaluation" in name:
        tier = 3
    else:
        tier = 4
    return (tier, len(name), name)


def _pick_xlsx_for_acres(folder: Path, acres: int) -> Path | None:
    """Pick best xlsx for one acreage inside ``folder`` (shallow: dir + one level)."""
    if not folder.is_dir():
        return None

    candidates: list[Path] = []

    # Acre subfolder layout (ua_band_inputs style) — collect then rank.
    sub = _UA_BAND_SUBDIRS.get(acres)
    if sub:
        subdir = folder / sub
        if subdir.is_dir():
            try:
                candidates.extend(p for p in subdir.glob("*.xlsx") if p.is_file())
            except (OSError, PermissionError):
                pass

    exact = folder / _UA_EXACT_FALLBACK[acres]
    if exact.is_file():
        candidates.append(exact)

    try:
        for pattern in ("*.xlsx", "*/*.xlsx"):
            for p in folder.glob(pattern):
                if p.is_file() and _path_matches_acres(p, acres):
                    candidates.append(p)
    except (OSError, PermissionError):
        pass

    if not candidates:
        return None
    # Prefer *1000sims* / full_evaluation over short ua_{6k,10k,15k}.xlsx names.
    return sorted(set(candidates), key=_rank_workbook)[0]


def _fill_from_dir(folder: Path, found: dict[int, Path]) -> None:
    """Fill missing acreage slots from one directory via exact names + globs."""
    if not folder.is_dir():
        return
    for acres in (6_000, 10_000, 15_000):
        if acres in found:
            continue
        hit = _pick_xlsx_for_acres(folder, acres)
        if hit is not None:
            found[acres] = hit


def _search_roots() -> list[Path]:
    """
    Roots for Spyder / Desktop workbook discovery.

    Includes script dir (``HERE``), cwd, parents, and common Desktop /
    Bioindustrial-Park / ggcode / covercress locations. ``HERE`` uses
    ``Path(__file__).resolve().parent`` so %runfile still finds siblings
    even when Spyder's cwd differs.
    """
    roots: list[Path] = [HERE, Path.cwd()]
    for parent in HERE.parents:
        roots.append(parent)
        if parent == parent.anchor or len(roots) > 12:
            break
    try:
        for parent in Path.cwd().parents:
            roots.append(parent)
            if parent == parent.anchor or len(roots) > 20:
                break
    except OSError:
        pass

    home = Path.home()
    desktop = home / "Desktop"
    roots.extend(
        [
            desktop,
            desktop / "Bioindustrial-Park",
            desktop / "ggcode",
            desktop / "ggcode" / "covercress",
            desktop / "Bioindustrial-Park" / "ggcode",
            desktop / "Bioindustrial-Park" / "ggcode" / "covercress",
            home / "ggcode" / "covercress",
            STORE,
            STORE / "ggcode" / "covercress",
        ]
    )

    # Dedup while preserving order.
    seen: set[Path] = set()
    out: list[Path] = []
    for r in roots:
        try:
            key = r.resolve() if r.exists() else r
        except OSError:
            key = r
        if key in seen:
            continue
        seen.add(key)
        out.append(r)
    return out


def _iter_analyses_results_dirs() -> list[Path]:
    """Candidate ``analyses/results`` / ``analysis/results`` folders."""
    out: list[Path] = []
    seen: set[Path] = set()
    for root in _search_roots():
        for rel in (
            Path("analyses") / "results",
            Path("analysis") / "results",
        ):
            p = root / rel
            try:
                key = p.resolve() if p.exists() else p
            except OSError:
                key = p
            if key in seen:
                continue
            seen.add(key)
            out.append(p)
    return out


def _iter_named_ua_result_dirs() -> list[Path]:
    """
    Discover directories named ``covercress_analysis_results_ua_band``.

    Search roots: script dir, cwd, parents, Desktop / Bioindustrial-Park /
    ggcode covercress tree (shallow).
    """
    expanded: list[Path] = []
    for root in _search_roots():
        expanded.append(root)
        expanded.append(root / "analyses" / "results")
        expanded.append(root / "analysis" / "results")
        expanded.append(root / "artifacts")

    seen: set[Path] = set()
    out: list[Path] = []

    def _add(p: Path) -> None:
        try:
            key = p.resolve() if p.exists() else p
        except OSError:
            key = p
        if key in seen:
            return
        seen.add(key)
        if p.is_dir() and p.name == UA_RESULTS_DIR_NAME:
            out.append(p)

    for root in expanded:
        _add(root / UA_RESULTS_DIR_NAME)
        if not root.is_dir():
            continue
        # One-level scan for the named folder (avoid deep Desktop rglob).
        try:
            for child in root.iterdir():
                if child.is_dir() and child.name == UA_RESULTS_DIR_NAME:
                    _add(child)
        except (OSError, PermissionError):
            continue
    return out


def _iter_ua_band_input_dirs() -> list[Path]:
    """``ua_band_inputs`` folders beside HERE/cwd/parents (Spyder-safe)."""
    out: list[Path] = [UA_BAND_INPUTS]
    for ar in _iter_analyses_results_dirs():
        out.append(ar / "ua_band_inputs")
    # Dedup
    seen: set[Path] = set()
    uniq: list[Path] = []
    for p in out:
        try:
            key = p.resolve() if p.exists() else p
        except OSError:
            key = p
        if key in seen:
            continue
        seen.add(key)
        uniq.append(p)
    return uniq


def _iter_band_plots_dirs() -> list[Path]:
    """``band_plots`` folders beside HERE/cwd/parents (Spyder-safe)."""
    out: list[Path] = [UA_BAND_PLOTS]
    for ar in _iter_analyses_results_dirs():
        out.append(ar / "band_plots")
    seen: set[Path] = set()
    uniq: list[Path] = []
    for p in out:
        try:
            key = p.resolve() if p.exists() else p
        except OSError:
            key = p
        if key in seen:
            continue
        seen.add(key)
        uniq.append(p)
    return uniq


def _search_locations_note(extra: list[Path] | None = None) -> str:
    lines = [
        f"  1. {UA_BAND_INPUTS} (+ cwd/parents ua_band_inputs)",
        f"  2. **/{UA_RESULTS_DIR_NAME}/ (HERE, cwd, parents, Desktop/ggcode/covercress)",
        f"  3. {UA_BAND_PLOTS} (+ cwd/parents band_plots)",
        f"  4. {UA_DIR_FALLBACK} (store artifacts fallback)",
    ]
    if extra:
        lines.append("  discovered named dirs:")
        for p in extra:
            lines.append(f"    - {p}")
    return "\n".join(lines)


def _resolve_ua_files() -> dict[int, Path]:
    """
    Resolve 6k / 10k / 15k UA workbooks. Search order:

    1. ``ua_band_inputs`` 1000-sim paths (HERE, then cwd/parents)
    2. Any dir named ``covercress_analysis_results_ua_band``
       (HERE, cwd, parents, Desktop / Bioindustrial-Park / ggcode covercress)
    3. ``analyses/results/band_plots`` (HERE, then cwd/parents)
    4. Project store ``artifacts/ua-results/ua_{6k,10k,15k}.xlsx``

    Within a directory, prefer ``*1000sims*`` xlsx when exact names differ.
    Paths are anchored on ``Path(__file__).resolve().parent`` so Spyder
    ``%runfile`` still resolves workbooks when the console cwd differs.
    """
    found: dict[int, Path] = {}
    named_dirs = _iter_named_ua_result_dirs()

    # 1. Preferred ua_band_inputs layout (script-relative exact, then discovery)
    for acres, path in UA_FILES.items():
        if path.is_file():
            found[acres] = path
    for folder in _iter_ua_band_input_dirs():
        if not folder.is_dir():
            continue
        before = len(found)
        _fill_from_dir(folder, found)
        if len(found) > before:
            print(f"UA workbooks: ua_band_inputs under {folder}")
        if len(found) == 3:
            return found

    # 2. Named results folder (user Desktop / Bioindustrial-Park layout)
    for folder in named_dirs:
        before = len(found)
        _fill_from_dir(folder, found)
        if len(found) > before:
            print(f"UA workbooks: using {folder}")
        if len(found) == 3:
            return found

    # 3. analyses/results/band_plots (local Spyder companion folder + cwd)
    for folder in _iter_band_plots_dirs():
        if not folder.is_dir():
            continue
        before = len(found)
        _fill_from_dir(folder, found)
        if len(found) > before:
            print(f"UA workbooks: band_plots under {folder}")
        if len(found) == 3:
            return found

    # 4. Project store artifacts (typically 100-sim mirrors)
    artifact_hits = {
        acres: UA_DIR_FALLBACK / name
        for acres, name in _UA_EXACT_FALLBACK.items()
    }
    for acres, path in artifact_hits.items():
        if acres not in found and path.is_file():
            found[acres] = path
    if len(found) == 3:
        print(
            "note: local ua_band_inputs / "
            f"{UA_RESULTS_DIR_NAME} / band_plots incomplete; "
            f"using store fallback under {UA_DIR_FALLBACK}"
        )
        return found

    missing_acres = [a for a in (6_000, 10_000, 15_000) if a not in found]
    raise SystemExit(
        "missing UA workbooks. Looked in:\n"
        f"{_search_locations_note(named_dirs)}\n"
        f"missing acres: {missing_acres}\n"
        f"found so far: { {a: str(p) for a, p in found.items()} }"
    )


def _read_raw_samples(path: Path, acres: int) -> pd.DataFrame:
    raw = pd.read_excel(path, sheet_name="Raw data", header=None)
    data = raw.iloc[3:].copy()
    df = pd.DataFrame(
        {
            "acres_cc": acres,
            "flow_cc_kg_h": pd.to_numeric(data.iloc[:, COL_FLOW_CC], errors="coerce"),
            "operating_days_cc_raw": pd.to_numeric(data.iloc[:, COL_DAYS_CC], errors="coerce"),
            "operating_days_soy_raw": pd.to_numeric(data.iloc[:, COL_DAYS_SOY], errors="coerce"),
            "mpsp_L": pd.to_numeric(data.iloc[:, COL_MPSP_L], errors="coerce"),
            # Primary storytelling CI = economic allocation [g-CO2-eq/MJ]
            "ci_economic": pd.to_numeric(data.iloc[:, COL_CI_ECONOMIC], errors="coerce"),
            # Optional siblings kept for audits / alternate plots
            "ci_hybrid": pd.to_numeric(data.iloc[:, COL_CI_HYBRID], errors="coerce"),
            "ci_mass": pd.to_numeric(data.iloc[:, COL_CI_MASS], errors="coerce"),
            "ci_energy": pd.to_numeric(data.iloc[:, COL_CI_ENERGY], errors="coerce"),
            "sim_id": pd.to_numeric(data.iloc[:, 0], errors="coerce"),
        }
    )
    df = df.dropna(subset=["operating_days_cc_raw", "mpsp_L"]).reset_index(drop=True)
    df["n_file"] = len(df)
    df["source_file"] = path.name
    return df


def _snap_day(d: float) -> int:
    return int(min(DAY_GRID, key=lambda g: abs(g - d)))


def _pcts(series: pd.Series) -> dict[str, float]:
    s = series.dropna().astype(float)
    if s.empty:
        return {f"p{p:02d}" if p != 50 else "median": np.nan for p in PCTS}
    out = {}
    for p in PCTS:
        key = "median" if p == 50 else f"p{p:02d}"
        out[key] = float(np.percentile(s.to_numpy(), p))
    return out


def aggregate_by_cc_days(samples: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """
    Bin Monte Carlo draws by nearest CoverCress day on the 60…200 grid.

    Audit / Excel summary only — default figures use ``plot_hero_smooth`` /
    ``plot_ci_smooth`` on raw samples (no binned companion PNGs).
    Soy not faceted — ``operating_days_soy=200`` is plot packaging only.
    CI percentiles are from **economic allocation**.
    """
    s = samples.copy()
    s["operating_days_cc"] = s["operating_days_cc_raw"].map(_snap_day)
    s = s[s["operating_days_cc"].isin(DAY_GRID)].copy()

    rows = []
    detail_rows = []
    for acres, g_acre in s.groupby("acres_cc"):
        n_file = int(g_acre["n_file"].iloc[0])
        src = str(g_acre["source_file"].iloc[0])
        for day, g in g_acre.groupby("operating_days_cc"):
            n = len(g)
            mpsp = _pcts(g["mpsp_L"])
            ci = _pcts(g["ci_economic"])
            flow_med = float(g["flow_cc_kg_h"].median())
            flow_p25 = float(np.percentile(g["flow_cc_kg_h"], 25))
            flow_p75 = float(np.percentile(g["flow_cc_kg_h"], 75))
            soy_med = float(g["operating_days_soy_raw"].median())
            day_raw_med = float(g["operating_days_cc_raw"].median())
            flow_plot = flow_med if np.isfinite(flow_med) else flow_kg_h(acres, day)
            flow60 = dict(zip(ACRE_BANDS, FLOW_AT_60D)).get(int(acres), np.nan)

            row = {
                "acres_cc": int(acres),
                "operating_days_cc": int(day),
                "operating_days_soy": 200,
                "flow_cc_kg_h": flow_plot,
                "flow_cc_kg_h_at_60d": flow60,
                "flow_cc_kg_h_p25": flow_p25,
                "flow_cc_kg_h_median": flow_med,
                "flow_cc_kg_h_p75": flow_p75,
                "mpsp_p05": mpsp["p05"],
                "mpsp_p25": mpsp["p25"],
                "mpsp_median": mpsp["median"],
                "mpsp_p75": mpsp["p75"],
                "mpsp_p95": mpsp["p95"],
                "ci_p05": ci["p05"],
                "ci_p25": ci["p25"],
                "ci_median": ci["median"],
                "ci_p75": ci["p75"],
                "ci_p95": ci["p95"],
                "ci_allocation": "economic",
                "n_samples": n,
                "n_file": n_file,
                "days_cc_raw_median": day_raw_med,
                "days_soy_raw_median": soy_med,
                "source": "ANALYSIS_UA",
                "source_file": src,
                "mpsp_unit": "USD_per_L",
                "notes": (
                    "MPSP from TEA 'Minimum selling price (per L) [$/L]'; "
                    "CI from LCA 'CI economic allocation [g-CO2-eq/MJ]'; "
                    "binned by nearest CoverCress day; soy not faceted."
                ),
            }
            rows.append(row)
            detail_rows.append({**row, "band_ok_for_iqr": n >= MIN_N_FOR_BAND})

    summary = pd.DataFrame(rows).sort_values(
        ["acres_cc", "operating_days_cc"]
    ).reset_index(drop=True)
    detail = pd.DataFrame(detail_rows).sort_values(
        ["acres_cc", "operating_days_cc"]
    ).reset_index(drop=True)
    return summary, detail


def _figure_note(summary: pd.DataFrame) -> str:
    parts = []
    for acres in ACRE_BANDS:
        sub = summary[summary["acres_cc"] == acres]
        if sub.empty:
            continue
        n_file = int(sub["n_file"].iloc[0])
        days = ",".join(str(int(d)) for d in sorted(sub["operating_days_cc"].unique()))
        parts.append(f"{acres // 1000}k n={n_file} (days {days})")
    sample_note = "; ".join(parts)
    return (
        "ANALYSIS_UA from ua_band_inputs / "
        f"{UA_RESULTS_DIR_NAME} / band_plots / store ua_6k·10k·15k Raw data. "
        f"Sample sizes: {sample_note}. "
        "MPSP already [$·L-1] in Excel (no gal→L). "
        "CI = economic allocation [g CO2 / MJ] (Raw data col 102). "
        f"Jet-fuel CI band {DEFAULT_JET_CI_LOW:.0f}–{DEFAULT_JET_CI_HIGH:.0f} g CO2 / MJ. "
        "No soy-day facets — percentiles pool across sampled soy days. "
        "Primary figure = three acreage facets (plot_hero_smooth / plot_ci_smooth)."
    )


def _copy_to_media(paths: list[Path]) -> list[Path]:
    MEDIA_DIR.mkdir(parents=True, exist_ok=True)
    copied: list[Path] = []
    for src in paths:
        if src is None or not Path(src).is_file():
            continue
        src = Path(src)
        for p in (src, src.with_suffix(".pdf")):
            if p.is_file():
                dest = MEDIA_DIR / p.name
                shutil.copy2(p, dest)
                copied.append(dest)
                print(f"media: {dest}")
    return copied


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    MEDIA_DIR.mkdir(parents=True, exist_ok=True)
    ua_files = _resolve_ua_files()

    frames = []
    for acres, path in ua_files.items():
        frames.append(_read_raw_samples(path, acres))
        print(f"loaded {path}: acres={acres} n={len(frames[-1])}")

    samples = pd.concat(frames, ignore_index=True)
    summary, detail = aggregate_by_cc_days(samples)
    print(f"binned rows: {len(summary)}")
    print(summary.groupby("acres_cc")["n_samples"].sum().to_string())
    print(
        "CI economic allocation [g CO2 / MJ]: "
        f"median={samples['ci_economic'].median():.2f} "
        f"range={samples['ci_economic'].min():.2f}–{samples['ci_economic'].max():.2f}"
    )

    xlsx_path = OUT_DIR / "story_real_ua_percentiles.xlsx"
    with pd.ExcelWriter(xlsx_path, engine="openpyxl") as xl:
        summary.to_excel(xl, sheet_name="ua_summary", index=False)
        detail.to_excel(xl, sheet_name="bin_detail", index=False)
        mapping = pd.DataFrame(
            [
                {
                    "workbook": (
                        "ua_band_inputs/*_1000_band/*1000sims*.xlsx | "
                        f"{UA_RESULTS_DIR_NAME} | band_plots | "
                        "artifacts/ua-results/ua_{6k,10k,15k}.xlsx"
                    ),
                    "sheet": "Raw data",
                    "role": "CoverCress feed flow [kg/hr]",
                    "col_index_0based": COL_FLOW_CC,
                },
                {
                    "workbook": "same",
                    "sheet": "Raw data",
                    "role": "CoverCress operating days",
                    "col_index_0based": COL_DAYS_CC,
                },
                {
                    "workbook": "same",
                    "sheet": "Raw data",
                    "role": "Soy operating days (not faceted)",
                    "col_index_0based": COL_DAYS_SOY,
                },
                {
                    "workbook": "same",
                    "sheet": "Raw data",
                    "role": "MPSP [$/L]",
                    "col_index_0based": COL_MPSP_L,
                },
                {
                    "workbook": "same",
                    "sheet": "Raw data",
                    "role": "CI economic allocation [g-CO2-eq/MJ] (PRIMARY)",
                    "col_index_0based": COL_CI_ECONOMIC,
                },
                {
                    "workbook": "same",
                    "sheet": "Raw data",
                    "role": "CI hybrid [g-CO2-eq/MJ] (reference only)",
                    "col_index_0based": COL_CI_HYBRID,
                },
                {
                    "workbook": "same",
                    "sheet": "Raw data",
                    "role": "CI mass allocation [g-CO2-eq/MJ]",
                    "col_index_0based": COL_CI_MASS,
                },
                {
                    "workbook": "same",
                    "sheet": "Raw data",
                    "role": "CI energy allocation [g-CO2-eq/MJ]",
                    "col_index_0based": COL_CI_ENERGY,
                },
            ]
        )
        mapping.to_excel(xl, sheet_name="column_mapping", index=False)
        meta = pd.DataFrame(
            [
                {"key": "n_6k", "value": len(frames[0])},
                {"key": "n_10k", "value": len(frames[1])},
                {"key": "n_15k", "value": len(frames[2])},
                {"key": "day_grid", "value": ",".join(map(str, DAY_GRID))},
                {
                    "key": "soy_handling",
                    "value": "pooled (no facets); operating_days_soy=200 is plot packaging only",
                },
                {"key": "mpsp_unit_in_excel", "value": "USD_per_L"},
                {
                    "key": "ci_primary",
                    "value": "CI economic allocation [g-CO2-eq/MJ] (Raw data col 102)",
                },
                {
                    "key": "ci_units",
                    "value": "g-CO2-eq/MJ in Excel → plotted as [g CO2 / MJ] (no conversion)",
                },
                {
                    "key": "jet_ci_band",
                    "value": f"{DEFAULT_JET_CI_LOW:.0f}–{DEFAULT_JET_CI_HIGH:.0f} g CO2 / MJ",
                },
                {"key": "source_label", "value": "ANALYSIS_UA"},
                {
                    "key": "market_band",
                    "value": (
                        f"user market_L_range ({DEFAULT_MARKET_LOW_L:.2f}, "
                        f"{DEFAULT_MARKET_HIGH_L:.2f}) $/L"
                    ),
                },
                {
                    "key": "layout",
                    "value": "three facet panels by acreage (subplots 1×3)",
                },
            ]
        )
        meta.to_excel(xl, sheet_name="meta", index=False)

    print(f"wrote {xlsx_path}")
    note = _figure_note(summary)

    # Storytelling figure set = smooth MPSP + smooth CI only (PNG + PDF each).
    # No binned heroes, binned CI, cards, overlays, or legacy filename aliases.
    hero = plot_hero_smooth(
        samples,
        OUT_DIR / "story_hero_lines_real_ua.png",
        n_neighbors=DEFAULT_N_NEIGHBORS,
        half_window=DEFAULT_HALF_WINDOW,
        n_grid=DEFAULT_N_GRID,
        smooth_sigma_days=DEFAULT_SMOOTH_SIGMA_DAYS,
        note=note,
        market_low=DEFAULT_MARKET_LOW_L,
        market_high=DEFAULT_MARKET_HIGH_L,
        market_is_placeholder=False,
    )
    print(f"hero smooth (1×3 facets): {hero}")
    print(
        f"market_L_range: ({DEFAULT_MARKET_LOW_L:.2f}, {DEFAULT_MARKET_HIGH_L:.2f}) $/L"
    )

    ci = plot_ci_smooth(
        samples,
        OUT_DIR / "story_ci_economic_allocation_smooth.png",
        ci_col="ci_economic",
        n_neighbors=DEFAULT_N_NEIGHBORS,
        half_window=DEFAULT_HALF_WINDOW,
        n_grid=DEFAULT_N_GRID,
        smooth_sigma_days=DEFAULT_SMOOTH_SIGMA_DAYS,
        note=note,
        jet_ci_low=DEFAULT_JET_CI_LOW,
        jet_ci_high=DEFAULT_JET_CI_HIGH,
    )
    print(f"CI economic smooth (1×3 facets): {ci}")
    print(
        f"jet CI band: ({DEFAULT_JET_CI_LOW:.0f}, {DEFAULT_JET_CI_HIGH:.0f}) g CO2 / MJ"
    )

    media_paths = _copy_to_media([hero, ci])

    print("\ncoverage (acres × day → n):")
    pivot = summary.pivot_table(
        index="operating_days_cc", columns="acres_cc", values="n_samples", fill_value=0
    )
    print(pivot.to_string())
    print(f"\nmedia files written: {len(media_paths)} under {MEDIA_DIR}")


if __name__ == "__main__":
    main()
