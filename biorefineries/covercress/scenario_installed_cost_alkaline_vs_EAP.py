#!/usr/bin/env python3
"""Soy alkaline vs soy EAP installed equipment cost, shown in % (Guest / CABBI).

(a) Share of total installed cost by group (100% stacked bars).
(b) Contribution of each group to the alkaline-vs-EAP difference,
    as % of EAP total installed cost (waterfall from EAP = 100%).
(c) Process drivers behind (b): alkaline relative to EAP [%].

Installed costs [MM$] come from the tea_alkaline breakdown workbooks
(soy alkaline, soy EAP). Process drivers are baseline simulations of
system_soy_alkaline and system_soy_EAP (2,548 kg/h soybean).
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import AutoMinorLocator, PercentFormatter

CABBI_COLORS = {
    'blue': '#82cfd0',
    'teal': '#00a996',
    'teal_green': '#1a8476',
    'green': '#007f3d',
    'orange': '#fcb813',
    'brown': '#98876e',
    'grey': '#e1deda',
    'black': '#403a48',
    'red': '#e76f51',
}

FONT_PT = 11
LABEL_PT = 12
NOTE_PT = 8

GROUPS = [
    'feedstock',
    'oil extraction',
    'protein extraction',
    'HEFA SAF',
    'wastewater system',
    'storage',
    'boiler & turbogenerator',
    'cooling utility facilities',
    'other facilities',
]

INSTALLED_MM = {
    'Alkaline': [0.55707, 1.981322, 1.507247, 1.989714, 13.8127,
                 0.613866, 9.998048, 0.226502, 0.356342],
    'EAP': [0.55707, 1.981322, 2.988711, 1.968652, 9.934547,
            0.613856, 8.785733, 0.287468, 0.322143],
}

GROUP_COLORS = {
    'feedstock': CABBI_COLORS['grey'],
    'oil extraction': CABBI_COLORS['blue'],
    'protein extraction': CABBI_COLORS['green'],
    'HEFA SAF': CABBI_COLORS['teal'],
    'wastewater system': CABBI_COLORS['brown'],
    'storage': '#c9c3bb',
    'boiler & turbogenerator': CABBI_COLORS['orange'],
    'cooling utility facilities': '#b9e6e6',
    'other facilities': '#8a8494',
}

# Baseline process drivers (soy, 2,548 kg/h): (label, alkaline, EAP)
DRIVERS = [
    ('Fresh extraction\nwater', 48_713, 27_864),
    ('UF permeate to\nwastewater', 46_228, 26_633),
    ('Solids to\nboiler', 1_266, 834),
    ('Protein\nrecovered', 542, 974),
]


def _out_dir() -> Path:
    return Path(__file__).resolve().parent / 'manuscript_figures'


def _style_axis(ax):
    for side in ('top', 'right'):
        ax.spines[side].set_visible(False)
    for lab in ax.get_xticklabels() + ax.get_yticklabels():
        lab.set_fontweight('bold')


def plot_shares(ax, alk, eap):
    systems = ['EAP', 'Alkaline']
    data = {'EAP': eap, 'Alkaline': alk}
    y = np.arange(len(systems))
    for yi, name in zip(y, systems):
        vals = data[name]
        shares = vals / vals.sum() * 100.0
        left = 0.0
        for g, s in zip(GROUPS, shares):
            ax.barh(yi, s, left=left, height=0.6, color=GROUP_COLORS[g],
                    edgecolor=CABBI_COLORS['black'], linewidth=0.6, zorder=3)
            if s >= 9.0:
                ax.text(left + s / 2, yi, f'{s:.0f}%', ha='center', va='center',
                        fontsize=FONT_PT - 1, fontweight='bold',
                        color=CABBI_COLORS['black'])
            elif g == 'protein extraction':
                ax.text(left + s / 2, yi + 0.33, f'{s:.0f}%', ha='center',
                        va='bottom', fontsize=FONT_PT - 1, fontweight='bold',
                        color=CABBI_COLORS['green'])
            left += s
    ax.set_yticks(y, [f'Soy {s}' for s in systems])
    ax.set_xlim(0, 100)
    ax.xaxis.set_major_formatter(PercentFormatter(decimals=0))
    ax.set_xlabel('Share of installed equipment cost', fontsize=LABEL_PT,
                  fontweight='bold')
    ax.set_title('(a) Installed cost share', loc='left', fontsize=LABEL_PT,
                 fontweight='bold')
    _style_axis(ax)


WATERFALL_MAIN = {
    'wastewater system': 'Wastewater\nsystem',
    'protein extraction': 'Protein\nextraction',
    'boiler & turbogenerator': 'Boiler &\nturbogen.',
}


def plot_waterfall(ax, alk, eap):
    base = eap.sum()
    contrib = (alk - eap) / base * 100.0
    steps = [(WATERFALL_MAIN[g], contrib[GROUPS.index(g)], GROUP_COLORS[g])
             for g in WATERFALL_MAIN]
    rest = sum(c for g, c in zip(GROUPS, contrib) if g not in WATERFALL_MAIN)
    steps.append(('Other\nunits', rest, GROUP_COLORS['other facilities']))

    labels = ['Soy\nEAP']
    running = 100.0
    ax.bar(0, 100.0, color=CABBI_COLORS['grey'],
           edgecolor=CABBI_COLORS['black'], linewidth=0.8, zorder=3)
    ax.text(0, 101.5, '100%', ha='center', va='bottom', fontsize=FONT_PT - 1,
            fontweight='bold')
    for k, (label, c, color) in enumerate(steps, start=1):
        bottom = running if c >= 0 else running + c
        ax.bar(k, abs(c), bottom=bottom, color=color,
               edgecolor=CABBI_COLORS['black'], linewidth=0.8, zorder=3)
        ax.plot([k - 1 + 0.4, k - 0.4], [running, running],
                color=CABBI_COLORS['black'], lw=0.7, zorder=2)
        running += c
        y_txt = max(running, running - c) + 1.5
        txt = '≈0%' if abs(c) < 0.05 else f'{c:+.1f}%'
        ax.text(k, y_txt, txt, ha='center', va='bottom',
                fontsize=FONT_PT - 1, fontweight='bold')
        labels.append(label)
    k_end = len(steps) + 1
    ax.plot([k_end - 1 + 0.4, k_end - 0.4], [running, running],
            color=CABBI_COLORS['black'], lw=0.7, zorder=2)
    ax.bar(k_end, running, color=CABBI_COLORS['black'],
           edgecolor=CABBI_COLORS['black'], linewidth=0.8, zorder=3, alpha=0.85)
    ax.text(k_end, running + 1.5, f'{running:.1f}%', ha='center', va='bottom',
            fontsize=FONT_PT - 1, fontweight='bold')
    labels.append('Soy\nalkaline')

    ax.set_xticks(range(len(labels)), labels, fontsize=FONT_PT - 1)
    ax.set_ylim(80, max(running, 100) + 12)
    ax.yaxis.set_major_formatter(PercentFormatter(decimals=0))
    ax.yaxis.set_minor_locator(AutoMinorLocator(2))
    ax.set_ylabel('Installed cost (% of soy EAP)', fontsize=LABEL_PT,
                  fontweight='bold')
    ax.set_title('(b) What drives the alkaline-vs-EAP difference', loc='left',
                 fontsize=LABEL_PT, fontweight='bold')
    ax.grid(axis='y', color=CABBI_COLORS['grey'], lw=0.8, zorder=0)
    _style_axis(ax)


def plot_drivers(ax):
    labels = [d[0] for d in DRIVERS]
    pct = np.array([(a / e - 1.0) * 100.0 for _, a, e in DRIVERS])
    colors = [CABBI_COLORS['brown'], CABBI_COLORS['brown'],
              CABBI_COLORS['orange'], CABBI_COLORS['green']]
    y = np.arange(len(labels))[::-1]
    ax.barh(y, pct, height=0.6, color=colors,
            edgecolor=CABBI_COLORS['black'], linewidth=0.8, zorder=3)
    ax.axvline(0, color=CABBI_COLORS['black'], lw=0.9, zorder=4)
    for yi, p, (_, a, e) in zip(y, pct, DRIVERS):
        ha = 'left' if p >= 0 else 'right'
        off = 3 if p >= 0 else -3
        ax.text(p + off, yi, f'{p:+.0f}%', ha=ha, va='center',
                fontsize=FONT_PT - 1, fontweight='bold')
    ax.set_yticks(y, labels, fontsize=FONT_PT - 1)
    lim = max(abs(pct)) * 1.35
    ax.set_xlim(-lim, lim)
    ax.xaxis.set_major_formatter(PercentFormatter(decimals=0))
    ax.set_xlabel('Alkaline relative to EAP', fontsize=LABEL_PT,
                  fontweight='bold')
    ax.set_title('(c) Process drivers', loc='left', fontsize=LABEL_PT,
                 fontweight='bold')
    ax.grid(axis='x', color=CABBI_COLORS['grey'], lw=0.8, zorder=0)
    _style_axis(ax)


def main():
    plt.rcParams.update({
        'font.family': 'Arial',
        'font.size': FONT_PT,
        'axes.unicode_minus': False,
        'pdf.fonttype': 42,
        'ps.fonttype': 42,
    })
    alk = np.array(INSTALLED_MM['Alkaline'])
    eap = np.array(INSTALLED_MM['EAP'])

    fig = plt.figure(figsize=(15.5, 5.6))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.05, 1.35, 0.95], wspace=0.42)
    ax_a = fig.add_subplot(gs[0])
    ax_b = fig.add_subplot(gs[1])
    ax_c = fig.add_subplot(gs[2])

    plot_shares(ax_a, alk, eap)
    plot_waterfall(ax_b, alk, eap)
    plot_drivers(ax_c)

    handles = [plt.Rectangle((0, 0), 1, 1, facecolor=GROUP_COLORS[g],
                             edgecolor=CABBI_COLORS['black'], linewidth=0.6)
               for g in GROUPS]
    fig.legend(handles, GROUPS, loc='lower center', ncol=5, frameon=False,
               fontsize=FONT_PT - 1, bbox_to_anchor=(0.5, -0.02))

    fig.text(
        0.5, -0.075,
        'note: soy basis 2,548 kg/h; installed cost soy EAP 27.44 MM\\$, soy alkaline '
        f'31.04 MM\\$ ({(alk.sum() / eap.sum() - 1) * 100:+.1f}%). Alkaline uses a second '
        '1:10 water wash (30,387 kg/h), so more UF permeate goes to wastewater treatment; '
        'it recovers 49.6% of meal protein vs 89.1% for EAP, so more protein-rich solids '
        'are burned in the boiler.',
        ha='center', va='top', fontsize=NOTE_PT, color=CABBI_COLORS['black'],
        wrap=True,
    )
    fig.subplots_adjust(left=0.07, right=0.98, top=0.9, bottom=0.27)

    out = _out_dir()
    out.mkdir(parents=True, exist_ok=True)
    stem = out / 'scenario_installed_cost_alkaline_vs_EAP'
    for ext in ('png', 'pdf', 'svg'):
        kw = dict(bbox_inches='tight', facecolor='white')
        if ext == 'png':
            kw['dpi'] = 300
        fig.savefig(Path(f'{stem}.{ext}'), **kw)
        print(f'wrote {stem}.{ext}')

    contrib = (alk - eap) / eap.sum() * 100.0
    for g, a, e, c in zip(GROUPS, alk, eap, contrib):
        if abs(c) >= 0.05:
            print(f'{g:28s} {e:7.3f} -> {a:7.3f} MM$  '
                  f'({(a / e - 1) * 100:+6.1f}% of group, {c:+5.1f}% of EAP total)')


if __name__ == '__main__':
    main()
