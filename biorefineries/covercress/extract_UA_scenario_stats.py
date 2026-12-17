#!/usr/bin/env python3
"""Extract MPSP, CI economic-allocation, TAC, and product-yield percentiles.

Reads UA full_evaluation workbooks from
``analyses/results/scenario_comparison/`` and writes
``ua_scenario_percentiles.xlsx`` into that same folder.

Prefer name-based Raw-data column lookup; fall back to agile layout indices
(mpsp=83, yield=84, tci=91, aoc=93, ci_econ=102) when names are missing.

TAC is reconstructed per sample when explicit TAC columns are absent::

    FCI = TCI / (1 + WC_OVER_FCI)
    TAC_$/yr = AOC_$/yr + FCI / VENTURE_YEARS
    TAC_$/L  = TAC_$/yr * SAF_DENSITY_KG_PER_L / m_SAF_kg_yr

Output CI columns are ``ci_econ_p0``, ``ci_econ_p5``, … (economic allocation,
not hybrid). TAC columns are ``tac_L_*`` and ``tac_mm_yr_*``; TCI/AOC
percentiles are also written as ``tci_mm_*`` / ``aoc_mm_*``. Product yield
percentiles (``10^6 kg/yr``) are written as ``yield_mm_*``.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
COMPARISON_DIR = HERE / "analyses" / "results" / "scenario_comparison"
COMPARISON_DIR.mkdir(parents=True, exist_ok=True)

# TEA / unit constants for TAC reconstruction
VENTURE_YEARS = 30.0  # TEA duration (2016, 2046)
WC_OVER_FCI = 0.05
SAF_DENSITY_KG_PER_L = 0.78

# Fallback indices (agile full_evaluation layout)
COL_MPSP_L = 83
COL_YIELD = 84
COL_TCI = 91
COL_AOC = 93
COL_CI_ECONOMIC = 102

PCTS = (0, 5, 50, 75, 95, 100)
QKEYS = ("p0", "p5", "med", "p75", "p95", "p100")

# Name fragments matched against Raw-data feature rows (case-insensitive).
_MPSP_NAME_HINTS = (
    "minimum selling price (per l)",
    "minimum selling price (per L)",
)
_YIELD_NAME_HINTS = (
    "product yield [10^6 kg/yr]",
    "product yield",
)
_TCI_NAME_HINTS = (
    "total capital investment [10^6 $]",
    "total capital investment",
)
_AOC_NAME_HINTS = (
    "annual operating cost [10^6 $/yr]",
    "annual operating cost",
)
_CI_ECON_NAME_HINTS = (
    "ci economic allocation",
    "economic allocation",
    "CI Economic",
)
# Prefer explicit TAC columns when a future book includes them.
_TAC_L_NAME_HINTS = (
    "total annualized cost (per l)",
    "total annualized cost (per L)",
    "tac (per l)",
    "tac [$/l]",
)
_TAC_MM_NAME_HINTS = (
    "total annualized cost [10^6",
    "total annualized cost [10^6 $/yr]",
    "tac [10^6",
)

# All six full_evaluation copies live flat under scenario_comparison/
# (2026-12-06 without-composition UA set)
SCENARIO_XLSX: dict[str, Path | None] = {
    "agile EAP": COMPARISON_DIR / "1000sims"
    / "_covercress_agile_2026.12.11-11.10_1000sims_agile_1_full_evaluation.xlsx",
   
    "agile alkaline": COMPARISON_DIR / "1000sims"
    / "_covercress_agile_alkaline_2026.12.6-20.55_1000sims_agile_1_full_evaluation.xlsx",
    "soy meal": COMPARISON_DIR
    / "_covercress_meal_soy_2026.12.6-17.08_1000sims_soybean_1_full_evaluation.xlsx",
    "agile meal": COMPARISON_DIR / "1000sims"
    / "_covercress_agile_meal_2026.12.6-20.58_1000sims_agile_1_full_evaluation.xlsx",
    "soy alkaline": COMPARISON_DIR
    / "_soy_alkaline_2026.12.6-17.07_1000sims_soy_1_full_evaluation.xlsx",
    "soy EAP": COMPARISON_DIR
    / "_soy_EAP_2026.12.6-17.07_1000sims_soy_1_full_evaluation.xlsx",
}

# Metric prefixes written to the Excel summary
_METRIC_PREFIXES = (
    "mpsp",
    "ci_econ",
    "tac_L",
    "tac_mm_yr",
    "tci_mm",
    "aoc_mm",
    "yield_mm",
)


def _norm(text: object) -> str:
    if text is None or (isinstance(text, float) and np.isnan(text)):
        return ""
    return str(text).strip().lower().replace("−", "-")


def _find_col(raw: pd.DataFrame, hints: tuple[str, ...], fallback: int | None) -> int | None:
    """Return 0-based column index from feature-name rows, else ``fallback``.

    When ``fallback`` is ``None``, return ``None`` if no name match is found
    (used for optional explicit TAC columns).
    """
    n_scan = min(3, len(raw))
    for hint in hints:
        hint_n = hint.lower()
        for r in range(n_scan):
            for c, val in enumerate(raw.iloc[r].tolist()):
                cell = _norm(val)
                if not cell:
                    continue
                if hint_n in cell or cell in hint_n:
                    return int(c)
    return None if fallback is None else int(fallback)


def _reconstruct_tac(
    yield_mm: pd.Series,
    tci_mm: pd.Series,
    aoc_mm: pd.Series,
) -> tuple[pd.Series, pd.Series]:
    """Return (tac_L [$/L], tac_mm_yr [10^6 $/yr]) from yield/TCI/AOC metrics."""
    # Metrics are stored in 10^6 units; convert to absolute $ / kg / yr.
    tci = tci_mm.astype(float) * 1e6
    aoc = aoc_mm.astype(float) * 1e6
    m_saf = yield_mm.astype(float) * 1e6  # kg/yr
    fci = tci / (1.0 + WC_OVER_FCI)
    tac_yr = aoc + fci / VENTURE_YEARS
    tac_L = tac_yr * SAF_DENSITY_KG_PER_L / m_saf.replace(0.0, np.nan)
    tac_mm_yr = tac_yr / 1e6
    return tac_L, tac_mm_yr


def _read_raw_samples(path: Path) -> pd.DataFrame:
    raw = pd.read_excel(path, sheet_name="Raw data", header=None)
    mpsp_col = _find_col(raw, _MPSP_NAME_HINTS, COL_MPSP_L)
    yield_col = _find_col(raw, _YIELD_NAME_HINTS, COL_YIELD)
    tci_col = _find_col(raw, _TCI_NAME_HINTS, COL_TCI)
    aoc_col = _find_col(raw, _AOC_NAME_HINTS, COL_AOC)
    ci_col = _find_col(raw, _CI_ECON_NAME_HINTS, COL_CI_ECONOMIC)
    tac_L_col = _find_col(raw, _TAC_L_NAME_HINTS, None)
    tac_mm_col = _find_col(raw, _TAC_MM_NAME_HINTS, None)

    expected = {
        "mpsp": COL_MPSP_L,
        "yield": COL_YIELD,
        "tci": COL_TCI,
        "aoc": COL_AOC,
        "ci_econ": COL_CI_ECONOMIC,
    }
    found = {
        "mpsp": mpsp_col,
        "yield": yield_col,
        "tci": tci_col,
        "aoc": aoc_col,
        "ci_econ": ci_col,
    }
    if any(found[k] != expected[k] for k in expected):
        print(
            f"  columns: mpsp={mpsp_col} yield={yield_col} tci={tci_col} "
            f"aoc={aoc_col} ci_econ={ci_col} tac_L={tac_L_col} tac_mm={tac_mm_col} "
            f"({path.name})"
        )
    else:
        print(
            f"  columns: fallback mpsp={mpsp_col} yield={yield_col} tci={tci_col} "
            f"aoc={aoc_col} ci_econ={ci_col} tac_L={tac_L_col} tac_mm={tac_mm_col} "
            f"({path.name})"
        )

    samples = raw.iloc[3:].copy()
    mpsp = pd.to_numeric(samples.iloc[:, mpsp_col], errors="coerce")
    yield_mm = pd.to_numeric(samples.iloc[:, yield_col], errors="coerce")
    tci_mm = pd.to_numeric(samples.iloc[:, tci_col], errors="coerce")
    aoc_mm = pd.to_numeric(samples.iloc[:, aoc_col], errors="coerce")
    ci_econ = pd.to_numeric(samples.iloc[:, ci_col], errors="coerce")

    if tac_L_col is not None and tac_mm_col is not None:
        tac_L = pd.to_numeric(samples.iloc[:, tac_L_col], errors="coerce")
        tac_mm_yr = pd.to_numeric(samples.iloc[:, tac_mm_col], errors="coerce")
        print("  TAC: using explicit book columns")
    elif tac_L_col is not None:
        tac_L = pd.to_numeric(samples.iloc[:, tac_L_col], errors="coerce")
        # Reconstruct only the million-$/yr series if needed
        _, tac_mm_yr = _reconstruct_tac(yield_mm, tci_mm, aoc_mm)
        print("  TAC: explicit $/L column; reconstructing 10^6 $/yr")
    elif tac_mm_col is not None:
        tac_mm_yr = pd.to_numeric(samples.iloc[:, tac_mm_col], errors="coerce")
        m_saf = yield_mm.astype(float) * 1e6
        tac_yr = tac_mm_yr.astype(float) * 1e6
        tac_L = tac_yr * SAF_DENSITY_KG_PER_L / m_saf.replace(0.0, np.nan)
        print("  TAC: explicit 10^6 $/yr column; deriving $/L")
    else:
        tac_L, tac_mm_yr = _reconstruct_tac(yield_mm, tci_mm, aoc_mm)
        print("  TAC: reconstructed from TCI/AOC/yield")

    return pd.DataFrame(
        {
            "mpsp_L": mpsp,
            "ci_econ": ci_econ,
            "tac_L": tac_L,
            "tac_mm_yr": tac_mm_yr,
            "tci_mm": tci_mm,
            "aoc_mm": aoc_mm,
            "yield_mm": yield_mm,
        }
    )


def _pcts(series: pd.Series) -> dict[str, float]:
    s = series.dropna().astype(float)
    if s.empty:
        return {k: float("nan") for k in QKEYS}
    vals = np.percentile(s.to_numpy(), PCTS)
    return {k: float(v) for k, v in zip(QKEYS, vals)}


def _empty_metric_row() -> dict[str, float]:
    row: dict[str, float] = {}
    for prefix in _METRIC_PREFIXES:
        for k in QKEYS:
            row[f"{prefix}_{k}"] = float("nan")
    return row


def main() -> Path:
    rows = []
    missing: list[str] = []
    for name, path in SCENARIO_XLSX.items():
        row: dict[str, object] = {
            "scenario": name,
            "n": 0,
            "source_file": "" if path is None else path.name,
        }
        if path is None or not Path(path).is_file():
            print(f"MISSING: {name}")
            missing.append(name)
            row.update(_empty_metric_row())
            rows.append(row)
            continue
        df = _read_raw_samples(Path(path))
        series_map = {
            "mpsp": df["mpsp_L"],
            "ci_econ": df["ci_econ"],
            "tac_L": df["tac_L"],
            "tac_mm_yr": df["tac_mm_yr"],
            "tci_mm": df["tci_mm"],
            "aoc_mm": df["aoc_mm"],
            "yield_mm": df["yield_mm"],
        }
        row["n"] = int(df["mpsp_L"].dropna().shape[0])
        pct_cache: dict[str, dict[str, float]] = {}
        for prefix, series in series_map.items():
            pct = _pcts(series)
            pct_cache[prefix] = pct
            for k, v in pct.items():
                row[f"{prefix}_{k}"] = v
        print(
            name,
            "n=",
            row["n"],
            "mpsp_med=",
            pct_cache["mpsp"]["med"],
            "ci_econ_med=",
            pct_cache["ci_econ"]["med"],
            "tac_L_med=",
            pct_cache["tac_L"]["med"],
            "tac_mm_yr_med=",
            pct_cache["tac_mm_yr"]["med"],
            "yield_mm_med=",
            pct_cache["yield_mm"]["med"],
        )
        rows.append(row)

    out = COMPARISON_DIR / "ua_scenario_percentiles.xlsx"
    pd.DataFrame(rows).to_excel(out, index=False)
    print(f"wrote {out}")
    if missing:
        print("MISSING scenarios:", ", ".join(missing))
    return out


if __name__ == "__main__":
    main()
