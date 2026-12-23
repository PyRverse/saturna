# SPDX-License-Identifier: GPL-3.0-or-later
"""Native bulk differential transcript usage, with reference-based validation."""

from ._api import DTUFit, dtu, fit_dtu, test_dtu
from ._empirical import EmpiricalNullError
from ._filter import filter_transcripts
from ._glm import ModelFitError
from ._plot import plot_dtu, plot_empirical_null
from ._stagewise import stage_wise_test

__version__ = "0.2.0rc1"
__all__ = [
    "DTUFit", "EmpiricalNullError", "ModelFitError", "dtu", "filter_transcripts", "fit_dtu",
    "plot_dtu", "plot_empirical_null", "stage_wise_test", "test_dtu",
]
