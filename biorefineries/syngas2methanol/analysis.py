# -*- coding: utf-8 -*-
# BioSTEAM: The Biorefinery Simulation and Techno-Economic Analysis Modules
# Copyright (C) 2026, Yoel Cortes-Pena <yoelcortes@gmail.com>
#
# This module is under the UIUC open-source license. See
# github.com/BioSTEAMDevelopmentGroup/biosteam/blob/master/LICENSE.txt
# for license details.
"""
Stacked bar plot of the minimum selling price (MSP) of crude methanol for the
POME and EFB scenario, split into the contributions of the total capital
investment (TCI, bottom) and the operating cost (OPEX, top).

The OPEX contribution is the annual operating cost per liter of crude
methanol. The TCI contribution is the rest of the MSP: the sales at the MSP
less the annual operating cost (i.e., the return on and of the TCI,
including income taxes) per liter of crude methanol.

"""
import os
import numpy as np
import matplotlib.pyplot as plt
import biosteam as bst
from biosteam.utils import GG_colors
from biorefineries import syngas2methanol as s2m

__all__ = ('plot_MSP_contributions',)

def plot_MSP_contributions():
    biorefinery = s2m.Biorefinery(EFB=True)
    tea = biorefinery.tea
    crude_methanol = biorefinery.crude_methanol
    MSP = biorefinery.MSP() / s2m.SGD_to_USD # SGD/L
    volume = crude_methanol.F_vol * 1000 * tea.operating_hours # L/yr
    OPEX = tea.AOC / volume / s2m.SGD_to_USD # SGD/L
    TCI = MSP - OPEX # SGD/L
    price = s2m.methanol_price * crude_methanol.rho / 1000 / s2m.SGD_to_USD # SGD/L

    bst.plots.set_font(size=14)
    bst.plots.set_figure_size(width=6.6142 / 2 / 0.85, aspect_ratio=0.85)
    fig, ax = plt.subplots()
    ax.bar(0, TCI, width=0.35, color=GG_colors.blue.RGBn, edgecolor='k', linewidth=0.8)
    ax.bar(0, OPEX, bottom=TCI, width=0.35, color=GG_colors.red.RGBn, edgecolor='k', linewidth=0.8)
    ymax = 0.2 * np.ceil(1.2 * max(MSP, price) / 0.2)
    ax.axhline(price, color='grey', linestyle='--', linewidth=1.5, zorder=0)
    ax.text(0.48, price + 0.01 * ymax, 'Market price', color='grey', ha='right', va='bottom', fontsize=10)
    ax.text(0, MSP + 0.02 * ymax, f'{MSP:.2f}', ha='center', va='bottom', fontsize=12)
    ax.set_xlim(-0.5, 0.5)
    ax.set_ylim(0, ymax)
    bst.plots.style_axis(
        ax, xticks=[0], yticks=np.round(np.arange(0, ymax + 1e-6, 0.2), 1),
        xticklabels=['POME and EFB'],
    )
    ax.set_ylabel('MSP [SGD$\cdot$L$^-1$]')
    fig.tight_layout()
    fig.savefig(os.path.join(os.path.dirname(__file__), 'MSP_contributions.svg'), transparent=True)
    return fig, ax

if __name__ == '__main__':
    plot_MSP_contributions()
    plt.show()
