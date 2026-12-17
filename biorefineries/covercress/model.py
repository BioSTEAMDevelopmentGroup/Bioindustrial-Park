# -*- coding: utf-8 -*-
"""
Uncertainty / sensitivity analysis for CoverCress **agile year only**
(CoverCress + Soybean seasons).

EAP (``oil_extraction_sys`` / ``system_EAP``) has no uncertainty analysis.
Use this module or ``model_agile`` after simulating the agile plant::

    %runfile .../covercress/system_agile.py --wdir
    from biorefineries.covercress.model import (
        all_metrics_agile,
        conduct_uncertainity_analysis,
    )

    model = conduct_uncertainity_analysis(number_of_runs=100, notify_runs=10)

Edit distributions in::

    covercress/analyses/parameter_distributions/parameter-distributions_agile.xlsx

Results (baseline initial/end + full evaluation) go to::

    covercress/analyses/results/

``conduct_uncertainity_analysis`` is an alias of
``conduct_uncertainity_analysis_agile`` (implementation lives in
:mod:`biorefineries.covercress.model_agile`).
"""

from __future__ import annotations

from biorefineries.covercress.model_agile import *  # noqa: F401,F403
from biorefineries.covercress.model_agile import (
    DEFAULT_PARAMETER_DISTRIBUTIONS_AGILE,
    DEFAULT_RESULTS_DIR_AGILE,
    all_metrics_agile,
    build_agile_metrics,
    build_namespace_dict_agile,
    conduct_uncertainity_analysis_agile,
)

# Sole UA entry name (oleochemicals-style); always runs agile
conduct_uncertainity_analysis = conduct_uncertainity_analysis_agile
DEFAULT_PARAMETER_DISTRIBUTIONS = DEFAULT_PARAMETER_DISTRIBUTIONS_AGILE
DEFAULT_RESULTS_DIR = DEFAULT_RESULTS_DIR_AGILE
all_metrics = all_metrics_agile

__all__ = (
    'all_metrics',
    'all_metrics_agile',
    'build_agile_metrics',
    'build_namespace_dict_agile',
    'conduct_uncertainity_analysis',
    'conduct_uncertainity_analysis_agile',
    'DEFAULT_PARAMETER_DISTRIBUTIONS',
    'DEFAULT_PARAMETER_DISTRIBUTIONS_AGILE',
    'DEFAULT_RESULTS_DIR',
    'DEFAULT_RESULTS_DIR_AGILE',
)
