# -*- coding: utf-8 -*-
# BioSTEAM: The Biorefinery Simulation and Techno-Economic Analysis Modules
# Copyright (C) 2026, Yoel Cortes-Pena <yoelcortes@gmail.com>
#
# This module is under the UIUC open-source license. See
# github.com/BioSTEAMDevelopmentGroup/biosteam/blob/master/LICENSE.txt
# for license details.
"""
Stacked bar plots of the minimum selling price (MSP) and the global warming
potential (GWP) of crude methanol for the POME and EFB scenario.

The MSP is split into the contributions of the total capital investment
(TCI, bottom) and the operating cost (OPEX, top). The OPEX contribution is
the annual operating cost per liter of crude methanol. The TCI contribution
is the rest of the MSP: the sales at the MSP less the annual operating cost
(i.e., the return on and of the TCI, including income taxes) per liter of
crude methanol. The dashed line is the market price.

The GWP is split into the contributions of the inputs and the process
impacts, which add up to the GWP of crude methanol: the credited biogenic
carbon (below zero), the direct emissions (bottom), and the steam (top).
The dashed line is the well-to-gate GWP of the fossil methanol (from natural
gas) that the methanol in the crude methanol replaces. Neither includes
end-of-life emissions.

"""
import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import biosteam as bst
from biosteam.utils import GG_colors
from biorefineries import syngas2methanol as s2m

__all__ = ('plot_MSP_contributions', 'plot_GWP_contributions')

def plot_MSP_contributions():
    biorefinery = s2m.Biorefinery(EFB=True)
    tea = biorefinery.tea
    crude_methanol = biorefinery.crude_methanol
    MSP = biorefinery.MSP() / s2m.SGD_to_USD # SGD/L
    print(f'MSP: {MSP:.2f} SGD/L crude methanol')
    volume = crude_methanol.F_vol * 1000 * tea.operating_hours # L/yr
    OPEX = tea.AOC / volume / s2m.SGD_to_USD # SGD/L
    TCI = MSP - OPEX # SGD/L
    price = s2m.methanol_price * crude_methanol.rho / 1000 / s2m.SGD_to_USD # SGD/L

    bst.plots.set_font(size=14)
    bst.plots.set_figure_size(width=6.6142 / 4 / 0.85, aspect_ratio=1.7)
    fig, ax = plt.subplots()
    ax.bar(0, TCI, width=0.35, color=GG_colors.blue.RGBn, edgecolor='k', linewidth=0.8)
    ax.bar(0, OPEX, bottom=TCI, width=0.35, color=GG_colors.red.RGBn, edgecolor='k', linewidth=0.8)
    ymax = 0.2 * np.ceil(1.2 * max(MSP, price) / 0.2)
    ax.axhline(price, color='grey', linestyle='--', linewidth=1.5, zorder=0)
    ax.set_xlim(-0.5, 0.5)
    ax.set_ylim(0, ymax)
    bst.plots.style_axis(
        ax, xticks=[0], yticks=np.round(np.arange(0, ymax + 1e-6, 0.2), 1),
        xticklabels=['POME+EFB'],
    )
    ax.set_ylabel(r'MSP [SGD$\cdot$L$^{-1}$]')
    fig.tight_layout()
    fig.savefig(os.path.join(os.path.dirname(__file__), 'MSP_contributions.svg'), transparent=True)
    return fig, ax

def plot_GWP_contributions():
    biorefinery = s2m.Biorefinery(EFB=True)
    crude_methanol = biorefinery.crude_methanol
    table = bst.report.lca_displacement_allocation_table(
        [biorefinery.system], 'GWP', [crude_methanol],
    )
    impacts = table.iloc[:, -1] # kg CO2e/kg crude methanol
    contributions = pd.concat([impacts['Inputs'], impacts['Process impacts']])
    GWP = contributions.sum()
    print(f'GWP: {GWP:.2f} kg CO2e/kg crude methanol')
    fossil = s2m.fossil_methanol_GWP * crude_methanol.imass['Methanol'] / crude_methanol.F_mass # kg CO2e/kg crude methanol

    bst.plots.set_font(size=14)
    bst.plots.set_figure_size(width=6.6142 / 4 / 0.85, aspect_ratio=1.7)
    fig, ax = plt.subplots()
    colors = [GG_colors.blue.RGBn, GG_colors.red.RGBn, GG_colors.orange.RGBn, GG_colors.purple.RGBn, GG_colors.green.RGBn]
    positive = contributions[contributions > 0].sort_values(ascending=False)
    negative = contributions[contributions < 0].sort_values()
    # Emissions stack up from zero and credits stack down from zero
    for stack in (negative, positive):
        bottom = 0
        for value in stack:
            ax.bar(0, value, bottom=bottom, width=0.35, color=colors.pop(0), edgecolor='k', linewidth=0.8)
            bottom += value
    yticks = [-4, -3, -2, -1, 0, 1, 2]
    ax.axhline(0, color='k', linewidth=0.8)
    ax.axhline(fossil, color='grey', linestyle='--', linewidth=1.5)
    ax.set_xlim(-0.5, 0.5)
    ax.set_ylim(yticks[0], yticks[-1])
    bst.plots.style_axis(
        ax, xticks=[0], yticks=yticks,
        xticklabels=['POME+EFB'],
    )
    ax.set_ylabel(r'GWP [kg CO$_2$e$\cdot$kg$^{-1}$]')
    fig.tight_layout()
    fig.savefig(os.path.join(os.path.dirname(__file__), 'GWP_contributions.svg'), transparent=True)
    return fig, ax

if __name__ == '__main__':
    plot_MSP_contributions()
    plot_GWP_contributions()
    plt.show()
