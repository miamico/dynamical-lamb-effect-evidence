"""Refine the conditional detuning-width profile beyond the 0.05 kHz grid."""
import argparse
import json
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, minimize_scalar
from scipy.stats import f as f_distribution
from threadpoolctl import threadpool_limits

from ion_model_fit import read_data
from ion_noise_sensitivity import quasistatic_curve

ROOT = Path(__file__).resolve().parent


def refine(times, occupation, order, levels):
    """Reoptimize G at each trial width using an independent Gaussian average."""
    @lru_cache(maxsize=None)
    def fit_width(width_khz):
        def loss(rate_khz):
            detuning = 2 * np.pi * width_khz
            trace = quasistatic_curve(times, rate_khz, detuning, order=order, levels=levels)
            residual = trace[:, 1] - occupation
            return float(residual @ residual)

        fit = minimize_scalar(loss, method="bounded", bounds=(0.9, 1.15),
                              options={"xatol": 1e-7})
        if not fit.success:
            raise RuntimeError(fit.message)
        return float(fit.x), float(fit.fun)

    width_fit = minimize_scalar(lambda width: fit_width(width)[1],
                                bounds=(0, 0.8), method="bounded", options={"xatol": 5e-6})
    if not width_fit.success:
        raise RuntimeError(width_fit.message)
    dof = len(times) - 2
    threshold = width_fit.fun * (1 + f_distribution.ppf(0.95, 1, dof) / dof)
    upper = brentq(lambda width: fit_width(width)[1] - threshold, width_fit.x, .8, xtol=2e-6)
    return {
        "quadrature_order": order,
        "phonon_levels": levels,
        "best_width_kHz": float(width_fit.x),
        "best_G_over_2pi_kHz": fit_width(width_fit.x)[0],
        "threshold_sse": float(threshold),
        "zero_width_accepted": bool(fit_width(0)[1] <= threshold),
        "upper_profile_crossing_kHz": float(upper),
        "G_over_2pi_at_upper_crossing_kHz": fit_width(upper)[0],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--levels", type=int, default=6)
    parser.add_argument("--order", type=int, default=25)
    args = parser.parse_args()
    times, observed, _ = read_data(ROOT / "inputs/fig2_all_phonons.csv")
    with threadpool_limits(limits=1):
        report = refine(times, observed, args.order, args.levels)
    print(json.dumps(report, indent=2))
