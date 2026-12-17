"""Explore how CoverCress composition affects agile-system SAF MPSP.

For each Monte Carlo composition, this script changes OOO, LLL, LnLnLn, SSS,
NHP, PPP, and Protein in the CoverCress feed, proportionally rescales all other
components to close the composition at 100 wt%, re-simulates the agile plant,
and solves the SAF minimum selling price. It saves a CSV and seven-panel figure.

Each tracked component is sampled independently from the Uniform wt% bounds
provided by the user. Remaining feed components are proportionally rescaled.
"""

from __future__ import annotations

import csv
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import AutoMinorLocator, FormatStrFormatter, MaxNLocator
import numpy as np

from agile_scenario_mpsp_ci_plot import guest_group_colors


COMPOSITION_BOUNDS_WT_PERCENT = {
    'OOO': (5.6, 10.9),
    'LLL': (4.3, 7.7),
    'LnLnLn': (2.4, 4.14),
    'SSS': (0.1, 0.2),
    'NHP': (0.124, 0.2294),
    'PPP': (0.52, 0.94),
    'Protein': (19.99, 21.5),
}
COMPONENTS = tuple(COMPOSITION_BOUNDS_WT_PERCENT)
DISPLAY_NAMES = {
    'OOO': 'Triolein (OOO)',
    'LLL': 'Trilinolein (LLL)',
    'LnLnLn': 'Trilinolenin (LnLnLn)',
    'SSS': 'Tristearin (SSS)',
    'NHP': 'Non-hydratable phospholipids (NHP)',
    'PPP': 'Tripalmitin (PPP)',
    'Protein': 'Protein',
}
COLORS = {
    'OOO': guest_group_colors['Green'],
    'LLL': guest_group_colors['Red'],
    'LnLnLn': guest_group_colors['Blue'],
    'SSS': guest_group_colors['Yellow'],
    'NHP': guest_group_colors['Dark Blue'],
    'PPP': guest_group_colors['Orange'],
    'Protein': guest_group_colors['Purple'],
}

N_SAMPLES = 120
N_BINS = 6
RANDOM_SEED = 2718
SIMULATION_PASSES = 2
RERUN_SENSITIVITY = True # Set True to run a fresh Monte Carlo composition sweep.


def normalized_baseline_wt_percent():
    from biorefineries.covercress.chemicals_cc import covercress_composition_wt

    total = sum(covercress_composition_wt.values())
    return {key: 100.0 * value / total
            for key, value in covercress_composition_wt.items()}


def sample_compositions(rng):
    """Sample tracked components; close remaining feed components to 100 wt%."""
    baseline = normalized_baseline_wt_percent()
    remaining_components = [key for key in baseline if key not in COMPONENTS]
    fixed_sum = sum(baseline[key] for key in remaining_components)

    for _ in range(N_SAMPLES):
        composition = baseline.copy()
        for component, (low, high) in COMPOSITION_BOUNDS_WT_PERCENT.items():
            composition[component] = rng.uniform(low, high)

        remaining_wt = 100.0 - sum(composition[key] for key in COMPONENTS)
        if remaining_wt <= 0:
            raise ValueError('Sampled component wt% exceeds 100%; narrow the ranges.')
        scale = remaining_wt / fixed_sum
        for key in remaining_components:
            composition[key] = baseline[key] * scale
        yield composition


def apply_covercress_composition(composition_wt_percent):
    """Set the CoverCress feed composition while preserving its total feed rate."""
    import system_agile as model
    from biorefineries.covercress.chemicals_cc import covercress_composition_wt

    feed = model.covercress_feed
    total_feed = float(model.F_GATE_cc)
    debris_fraction = float(model.debris_frac)
    biomass_flow = total_feed * (1.0 - debris_fraction)

    for component in covercress_composition_wt:
        feed.imass[component] = 0.0
    feed.imass['Debris'] = total_feed * debris_fraction
    for component, wt_percent in composition_wt_percent.items():
        feed.imass[component] = biomass_flow * wt_percent / 100.0


def simulate_and_solve_mpsp(composition_wt_percent):
    import system_agile as model

    apply_covercress_composition(composition_wt_percent)
    model.covercress_sys.empty_recycles()
    model.soybean_sys.empty_recycles()
    for _ in range(SIMULATION_PASSES):
        model.agile.simulate()
    mpsp_usd_per_kg = model.saf_tea.solve_price(model.SAF)
    return float(mpsp_usd_per_kg) * float(model.SAF_liquid_density)


def run_sensitivity():
    rng = np.random.default_rng(RANDOM_SEED)
    rows = []
    for index, composition in enumerate(sample_compositions(rng), start=1):
        mpsp = simulate_and_solve_mpsp(composition)
        row = {'sample': index, 'MPSP_USD_per_L': mpsp}
        row.update({f'{component}_wt_pct': composition[component]
                    for component in COMPONENTS})
        rows.append(row)
        print(f'Composition {index:>3}/{N_SAMPLES}: MPSP = ${mpsp:.3f}')
    return rows


def load_saved_results(csv_path):
    with csv_path.open(newline='') as f:
        rows = list(csv.DictReader(f))
    for row in rows:
        row['sample'] = int(row['sample'])
        for key in row:
            if key != 'sample':
                row[key] = float(row[key])
    return rows


def plot_sensitivity(rows, output_path):
    mpsp = np.array([row['MPSP_USD_per_L'] for row in rows], dtype=float)
    fig, axes = plt.subplots(len(COMPONENTS), 1, figsize=(9.3, 17.2), sharey=True)
    fig.subplots_adjust(left=0.18, right=0.97, top=0.94, bottom=0.085, hspace=0.20)

    for ax, component in zip(axes, COMPONENTS):
        x = np.array([row[f'{component}_wt_pct'] for row in rows], dtype=float)
        edges = np.linspace(x.min(), x.max(), N_BINS + 1)
        bin_ids = np.clip(np.digitize(x, edges[1:-1]), 0, N_BINS - 1)
        groups = [mpsp[bin_ids == bin_id] for bin_id in range(N_BINS)]
        centers = (edges[:-1] + edges[1:]) / 2
        widths = np.diff(edges) * 0.72

        populated = [(center, width, group) for center, width, group
                     in zip(centers, widths, groups) if len(group)]
        boxes = ax.boxplot(
            [group for _, _, group in populated],
            positions=[center for center, _, _ in populated],
            widths=[width for _, width, _ in populated],
            patch_artist=True, showfliers=True,
            manage_ticks=False,
            medianprops=dict(color='black', linewidth=1.2),
            whiskerprops=dict(color='#4e4e4e', linewidth=0.9),
            capprops=dict(color='#4e4e4e', linewidth=0.9),
            boxprops=dict(edgecolor='#343a40', linewidth=0.8),
            flierprops=dict(marker='o', markersize=2.5, markerfacecolor='black',
                            markeredgecolor='black', alpha=0.55),
        )
        for box in boxes['boxes']:
            box.set_facecolor(COLORS[component])
            box.set_alpha(0.85)

        slope, intercept = np.polyfit(x, mpsp, 1)
        x_fit = np.linspace(x.min(), x.max(), 100)
        ax.plot(x_fit, slope * x_fit + intercept, color='#46515c', linewidth=1.5)
        ax.text(0.98, 0.86, f'slope = {slope:+.3f}',
                transform=ax.transAxes, ha='right', va='center', fontsize=8.5)
        low, high = COMPOSITION_BOUNDS_WT_PERCENT[component]
        ax.text(0.015, 0.86, f'{DISPLAY_NAMES[component]} · {low:g}–{high:g} wt%',
                transform=ax.transAxes, ha='left', va='center',
                fontsize=9, fontweight='bold', color='#343a40')

        ax.set_ylabel('MPSP [$ · L⁻¹]', fontsize=9.5, fontweight='bold')
        ax.set_xlabel('')
        ax.set_xlim(x.min() - 0.04 * (x.max() - x.min()),
                    x.max() + 0.04 * (x.max() - x.min()))
        ax.grid(axis='x', color='#dce3e8', linewidth=0.7)
        ax.set_axisbelow(True)
        ax.tick_params(axis='both', which='major', direction='inout',
                       top=True, right=True, length=5)
        ax.tick_params(axis='both', which='minor', direction='inout',
                       top=True, right=True, length=2.5, width=0.8)
        ax.xaxis.set_minor_locator(AutoMinorLocator(2))
        ax.xaxis.set_major_locator(MaxNLocator(nbins=5))
        decimals = 2 if x.max() < 1.0 else 1
        ax.xaxis.set_major_formatter(FormatStrFormatter(f'%.{decimals}f'))
        for spine in ax.spines.values():
            spine.set_color('#4e5458')
            spine.set_linewidth(0.8)

    component_legend = [
        Patch(facecolor=COLORS[component], edgecolor='#343a40',
              label=component)
        for component in COMPONENTS
    ]
    fig.legend(handles=component_legend, loc='upper center', ncol=6,
               frameon=False, bbox_to_anchor=(0.57, 0.99), fontsize=8.7)
    fig.text(0.57, 0.052, 'CoverCress feed composition [wt%]',
             ha='center', va='center', fontsize=9.2, fontweight='bold')
    fig.text(
        0.5, 0.008,
        f'{N_SAMPLES} simulated compositions sampled from the table’s independent Uniform wt% '
        'bounds. All other feed components were proportionally rescaled to close the composition at 100 wt%.',
        ha='center', va='bottom', fontsize=8, color='#536575', wrap=True,
    )
    fig.savefig(output_path, dpi=220, bbox_inches='tight', facecolor='white')
    fig.savefig(output_path.with_suffix('.svg'), bbox_inches='tight', facecolor='white')
    plt.show()


def main():
    output_dir = Path(__file__).resolve().parent
    csv_path = output_dir / 'covercress_composition_mpsp_sensitivity.csv'
    required_columns = {'MPSP_USD_per_L'} | {
        f'{component}_wt_pct' for component in COMPONENTS
    }
    saved_csv_is_current = False
    if csv_path.exists():
        with csv_path.open(newline='') as f:
            saved_columns = set(next(csv.reader(f), []))
        saved_csv_is_current = required_columns.issubset(saved_columns)

    if saved_csv_is_current and not RERUN_SENSITIVITY:
        rows = load_saved_results(csv_path)
        print(f'Using saved simulation results: {csv_path}')
    else:
        rows = run_sensitivity()
        with csv_path.open('w', newline='') as f:
            writer = csv.DictWriter(f, fieldnames=rows[0].keys())
            writer.writeheader()
            writer.writerows(rows)
    plot_sensitivity(rows, output_dir / 'covercress_composition_mpsp_sensitivity.png')
    print(f'Saved composition results: {csv_path}')
    print(f'Saved plot: {output_dir / "covercress_composition_mpsp_sensitivity.png"}')


if __name__ == '__main__':
    main()
