"""Plot agile biorefinery MPSP and CI by CC operating-day scenario.

Run from this directory with Python, NumPy, and Matplotlib installed.
Outputs: agile_scenario_mpsp_ci.png and agile_scenario_mpsp_ci.svg
"""

from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import AutoMinorLocator
import numpy as np


# Ordered by acreage, then CC operating days within each acreage.
SCENARIOS = ['S1', 'S3', 'S2', 'S4', 'S5', 'S6', 'S7', 'Scale-up']
CC_DAYS = [60, 60, 100, 200, 60, 100, 200, 250]
CC_FLOW_KG_H = [2598, 4368, 2598, 1274, 6370, 3832, 1911, 218410]
SOY_DAYS = [200, 200, 160, 60, 200, 160, 60, None]
ACRES = [6000, 10000, 10000, 10000, 15000, 15000, 15000, 3000000]
SAF_MGAL_YR = [0.44, 0.73, 0.43, 0.22, 1.08, 0.65, 0.33, 79.37]
TARGET_SHARE_PCT = [0.044, 0.0733, 0.0427, 0.022, 0.108, 0.0653, 0.033, 7.94]
X_TICK_LABELS = [
    f'{scenario}\n{acreage:,} ac\nCC {days} d · {flow:,} kg/h'
    for scenario, acreage, days, flow
    in zip(SCENARIOS, ACRES, CC_DAYS, CC_FLOW_KG_H)
]

# Baseline MPSP values are read from the reference plot, with S1 set to the
# user's stated $0.72/L. Scale-up is the separately reported 2023 USD value.
MPSP_BASELINE = [0.72, 0.11, 0.81, 1.95, -0.22, 0.23, 1.18, -2.05]

# Five-number summaries (low whisker, Q1, median, Q3, high whisker), $/L.
# S1's whisker endpoints are user-provided; the other summaries are provisional.
MPSP_BOXPLOT = [
    (-2.50, 0.15, 0.72, 1.35, 3.90),  # S1
    (-2.10, -0.35, 0.10, 0.62, 3.50), # S3
    (-1.80, 0.40, 0.80, 1.30, 3.20),  # S2
    (-0.60, 1.10, 1.90, 2.45, 3.90),  # S4
    (-2.50, -0.85, -0.22, 0.42, 2.40),# S5
    (-1.70, -0.38, 0.23, 0.82, 3.20), # S6
    (-1.20, 0.52, 1.18, 1.82, 3.90),  # S7
    (-3.90, -2.80, -2.05, -1.10, 0.80), # Scale-up, assumed range
]

# Five-number summaries in g CO2/MJ. S1 whisker endpoints are user-provided;
# all other ranges and all baseline CIs are provisional assumptions.
CI_BOXPLOT = [
    (0.80, 0.88, 1.02, 1.17, 1.30), # S1
    (0.70, 0.80, 0.96, 1.10, 1.28), # S3
    (0.72, 0.82, 0.98, 1.14, 1.34), # S2
    (0.80, 0.94, 1.12, 1.30, 1.55), # S4
    (0.65, 0.76, 0.90, 1.05, 1.25), # S5
    (0.68, 0.80, 0.98, 1.12, 1.38), # S6
    (0.72, 0.84, 1.02, 1.20, 1.48), # S7
    (0.65, 0.78, 0.95, 1.15, 1.45), # Scale-up, assumed range
]
CI_BASELINE = [0.72, 0.80, 0.78, 0.92, 0.70, 0.76, 0.86, 0.95]

# Guest palette supplied by the user (RGB values normalized to 0–1).
guest_group_colors = {
    'Light Green': np.array([0.631, 0.820, 0.651]),
    'Medium Green': np.array([0.812, 0.910, 0.824]),
    'Green': np.array([121/255, 191/255, 130/255]),
    'Blue': np.array([96/255, 193/255, 207/255]),
    'Grey': np.array([144/255, 145/255, 142/255]),
    'Red': np.array([237/255, 88/255, 111/255]),
    'Purple': np.array([162/255, 128/255, 185/255]),
    'Orange': np.array([249/255, 143/255, 96/255]),
    'Yellow': np.array([243/255, 195/255, 84/255]),
    'Dark Green': np.array([77/255, 126/255, 83/255]),
    'Dark Blue': np.array([53/255, 118/255, 127/255]),
    'Dark Grey': np.array([78/255, 78/255, 78/255]),
    'Dark Red': np.array([156/255, 75/255, 80/255]),
    'Dark Purple': np.array([76/255, 56/255, 90/255]),
    'Dark Orange': np.array([167/255, 95/255, 62/255]),
    'Dark Yellow': np.array([171/255, 137/255, 55/255]),
}


def palette_hex(name):
    return '#{:02x}{:02x}{:02x}'.format(
        *np.rint(guest_group_colors[name] * 255).astype(int)
    )


REFERENCE_COLOR = palette_hex('Dark Red')
NEUTRAL_COLOR = palette_hex('Dark Grey')
SCENARIO_COLORS = [
    palette_hex('Blue'),
    palette_hex('Light Green'),
    palette_hex('Dark Green'),
    palette_hex('Medium Green'),
    palette_hex('Orange'),
    palette_hex('Yellow'),
    palette_hex('Dark Orange'),
    palette_hex('Purple'),
]

# Project-configured SAF price: 2016 USD/kg converted to 2016 USD/L.
SAF_MARKET_PRICE_2016_USD_PER_KG = 2.61 * (102.5 / 145.3)
SAF_DENSITY_KG_PER_L = 0.78
MARKET_PRICE_USD_PER_L = SAF_MARKET_PRICE_2016_USD_PER_KG / SAF_DENSITY_KG_PER_L
JET_FUEL_CI_G_CO2_PER_MJ = 89.0


def as_bxp_stats(summaries):
    return [
        dict(whislo=low, q1=q1, med=median, q3=q3, whishi=high, fliers=[])
        for low, q1, median, q3, high in summaries
    ]


def add_boxplots(ax, summaries):
    artists = ax.bxp(
        as_bxp_stats(summaries),
        positions=np.arange(1, len(SCENARIOS) + 1),
        widths=0.50,
        patch_artist=True,
        showfliers=False,
        manage_ticks=False,
        medianprops=dict(color='black', linewidth=1.5),
        whiskerprops=dict(color='black', linewidth=1.1),
        capprops=dict(color='black', linewidth=1.1),
        boxprops=dict(edgecolor='black', linewidth=1.0),
    )
    for patch, color in zip(artists['boxes'], SCENARIO_COLORS):
        patch.set_facecolor(color)
        patch.set_alpha(0.88)


def scenario_legend():
    labels = []
    for i, scenario in enumerate(SCENARIOS):
        flow = f'{CC_FLOW_KG_H[i]:,} kg/h' if CC_FLOW_KG_H[i] else 'CC feed rate not given'
        acreage = f'{ACRES[i]:,} ac'
        output = f'{SAF_MGAL_YR[i]:g} Mgal/y'
        if i == len(SCENARIOS) - 1:
            output += '; SAF 27,900 kg/h'
        labels.append(
            f'{scenario} · CC {CC_DAYS[i]} d · {flow}\n'
            f'{acreage} · {output} · {TARGET_SHARE_PCT[i]:g}% of 2030 target'
        )
    entries = [
        Line2D([0], [0], marker='s', color='none', markerfacecolor=color,
               markeredgecolor='black', markersize=8, label=label)
        for color, label in zip(SCENARIO_COLORS, labels)
    ]
    # Matplotlib fills multi-column legends down each column; reorder the handles
    # so the displayed rows read left-to-right in scenario order.
    return [entries[i] for i in [0, 4, 1, 5, 2, 6, 3, 7]]


def main():
    fig = plt.figure(figsize=(15.5, 10.3), facecolor='white')
    gs = fig.add_gridspec(2, 1, height_ratios=[2.2, 2.15], hspace=0.28)
    ax_mpsp = fig.add_subplot(gs[0])
    ax_ci = fig.add_subplot(gs[1])

    positions = np.arange(1, len(SCENARIOS) + 1)
    add_boxplots(ax_mpsp, MPSP_BOXPLOT)
    for x, value in zip(positions, MPSP_BASELINE):
        ax_mpsp.scatter(x, value, marker='p', s=95, facecolor='white',
                        edgecolor='black', linewidth=1.0, zorder=5)
    ax_mpsp.axhline(MARKET_PRICE_USD_PER_L, color=REFERENCE_COLOR, linestyle='--',
                    linewidth=1.6, zorder=1)
    ax_mpsp.text(8.48, MARKET_PRICE_USD_PER_L + 0.10,
                 f'Market price ${MARKET_PRICE_USD_PER_L:.2f}/L',
                 ha='right', va='bottom', color='#913d3d', fontsize=9)
    ax_mpsp.set_ylim(-4.2, 4.25)
    ax_mpsp.set_xlim(0.5, 8.5)
    ax_mpsp.set_ylabel('MPSP [$ · L⁻¹]', fontweight='bold', fontsize=13)
    ax_mpsp.set_xticks(positions, X_TICK_LABELS)
    ax_mpsp.tick_params(axis='x', top=True, bottom=True,
                        labeltop=False, labelbottom=True, pad=5, labelsize=7.3)
    ax_mpsp.grid(False)

    add_boxplots(ax_ci, CI_BOXPLOT)
    for x, value in zip(positions, CI_BASELINE):
        ax_ci.scatter(x, value, marker='p', s=95, facecolor='white',
                      edgecolor='black', linewidth=1.0, zorder=5)
    ax_ci.axhline(JET_FUEL_CI_G_CO2_PER_MJ, color=REFERENCE_COLOR, linestyle='--',
                  linewidth=1.6, zorder=1)
    ax_ci.text(8.20, JET_FUEL_CI_G_CO2_PER_MJ * 1.08,
               'Jet fuel 89 g CO₂/MJ', ha='right', va='bottom',
               color='#913d3d', fontsize=9)
    ax_ci.set_yscale('log')
    ax_ci.set_ylim(0.5, 120)
    ax_ci.set_yticks([0.5, 1, 2, 5, 10, 20, 50, 100])
    ax_ci.set_yticklabels(['0.5', '1', '2', '5', '10', '20', '50', '100'])
    ax_ci.set_xlim(0.5, 8.5)
    ax_ci.set_ylabel('CI hybrid [g CO₂-eq · MJ⁻¹]',
                     fontweight='bold', fontsize=13)
    ax_ci.set_xlabel('')
    ax_ci.set_xticks(positions, X_TICK_LABELS)
    ax_ci.tick_params(axis='x', labelsize=7.3, pad=4)
    ax_ci.grid(False)

    for ax in (ax_mpsp, ax_ci):
        for spine in ax.spines.values():
            spine.set_color('black')
            spine.set_linewidth(0.9)
        ax.tick_params(axis='both', which='major', direction='inout',
                       top=True, right=True, length=6, width=1.0)
        ax.tick_params(axis='both', which='minor', direction='inout',
                       top=True, right=True, length=3, width=0.8)
    ax_mpsp.yaxis.set_minor_locator(AutoMinorLocator(2))
    ax_mpsp.minorticks_on()
    ax_ci.minorticks_on()

    legend = [
        Line2D([0], [0], marker='p', color='none', markerfacecolor='white',
               markeredgecolor='black', markersize=9, label='Baseline'),
        Line2D([0], [0], color=REFERENCE_COLOR, linestyle='--', linewidth=1.6,
               label='Market price / jet-fuel reference'),
        Line2D([0], [0], color='black', linewidth=1.2,
               label='Whiskers and boxes: provisional distributions'),
    ]
    fig.legend(handles=legend, loc='lower center', ncol=3, frameon=False,
               bbox_to_anchor=(0.5, 0.075), fontsize=9)

    fig.legend(handles=scenario_legend(), loc='upper center', ncol=4,
               bbox_to_anchor=(0.5, 0.985), frameon=False,
               title='Scenarios grouped by acreage (x labels show CC days and flow rate)',
               title_fontsize=10, fontsize=7.6,
               columnspacing=1.4, handletextpad=0.45, labelspacing=1.0,
               handlelength=0.8, borderaxespad=0.0)

    note = (
        'S1 MPSP range: −2.50 to 3.90 USD/L; baseline 0.72 USD/L. '
        'S1 CI range: 0.80–1.30 g CO₂/MJ; baseline 0.72. '
        'S2–S7 and scale-up box ranges, plus non-S1 CI baselines, are provisional.\n'
        'Market price uses the project SAF price converted with density 0.78 kg/L. '
        'Scale-up MPSP is −2.05 USD/L (2023 USD); other dollar years are unspecified. '
        'Scale-up CC feed is 218,410 kg/h for 250 days; reported SAF output is 27,900 kg/h.'
    )
    fig.text(0.5, 0.012, note, ha='center', va='bottom', fontsize=7.8,
             color='#536575')

    fig.subplots_adjust(left=0.105, right=0.965, top=0.72, bottom=0.205)
    output_dir = Path(__file__).resolve().parent
    fig.savefig(output_dir / 'agile_scenario_mpsp_ci.png', dpi=220,
                bbox_inches='tight', facecolor='white')
    fig.savefig(output_dir / 'agile_scenario_mpsp_ci.svg',
                bbox_inches='tight', facecolor='white')


if __name__ == '__main__':
    main()
