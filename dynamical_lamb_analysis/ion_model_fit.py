"""Fit a rate parameter in the Ramsey-derived white-dephasing model.

Run next to ion_forward.py. The input CSV contains t_ms, value and optionally
halfbar; a series column, if present, must identify the driven phonons as n_on.
The primary fit weights all points equally. The halfbar-weighted diagnostic
uses only rows with a recoverable half-width. The model underestimates late-cycle contrast, so its rate and noise derivatives are diagnostics. It does not assume the published
whiskers have a known confidence level.
"""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, minimize_scalar
from scipy.special import j1
from scipy.stats import f as f_distribution

from ion_forward import open_curves


def read_data(path):
    with path.open() as data:
        rows = [row for row in csv.DictReader(data) if row.get('series', 'n_on') == 'n_on']
    rows.sort(key=lambda row: float(row['t_ms']))
    times = np.array([float(row['t_ms']) for row in rows])
    observed = np.array([float(row['value']) for row in rows])
    widths = np.array([float(row.get('halfbar') or 'nan') for row in rows])
    return times, observed, widths


def fit_model(times, observed, scales, levels=8, calibration=None, local_bracket=None):
    settings = {} if calibration is None else calibration

    def deviations(rate):
        trace = open_curves(levels, times, pair_rate_khz=rate, **settings)
        return trace[:, 2] - observed

    def loss(rate):
        return float(np.sum((deviations(rate) / scales) ** 2))

    if local_bracket is None:
        grid = np.linspace(0.5, 1.5, 25)  # Population frequencies 1–3 kHz.
        index = int(np.argmin([loss(rate) for rate in grid]))
        if not 0 < index < len(grid) - 1:
            raise ValueError('Rate search reached the edge of the population-frequency window.')
        local_bracket = grid[index - 1], grid[index + 1]
    optimum = minimize_scalar(loss, method='bounded', bounds=local_bracket,
                              options={'xatol': 3e-8})
    if not optimum.success:
        raise RuntimeError(optimum.message)
    return optimum.x, deviations(optimum.x), loss


def analyze(path, sensitivity=True):
    t, observed, half_width = read_data(path)
    scale = np.ones_like(t)
    nominal_rate = 1.92 * j1(1.5)
    rate, residual, loss = fit_model(t, observed, scale)
    dof = len(t) - 1
    sse = float(residual @ residual)
    level = sse * (1 + f_distribution.ppf(0.95, 1, dof) / dof)
    lower, upper = (brentq(lambda x: loss(x) - level, *interval) for interval in
                    [(rate - 0.1, rate), (rate, rate + 0.1)])
    local = rate - 0.05, rate + 0.05
    rate_six, _, _ = fit_model(t, observed, scale, levels=6, local_bracket=local)
    report = {
        'observations': len(t),
        'nominal_G_over_2pi_kHz': nominal_rate,
        'fitted_G_over_2pi_kHz': rate,
        'rms_phonons_nominal': float(np.sqrt(loss(nominal_rate) / len(t))),
        'rms_phonons_fitted': float(np.sqrt(sse / len(t))),
        'conditional_95_percent_profile_F_interval_kHz': [lower, upper],
        'interval_assumption': 'Approximate nonlinear profile F, independent equal-variance Gaussian residuals, all reported noise parameters fixed. Model discrepancy and calibration covariance are outside this interval.',
        'cutoff_change_8_minus_6_kHz': rate - rate_six
    }
    usable = np.isfinite(half_width) & (half_width > 0)
    if np.count_nonzero(usable) >= 3:
        weighted_rate, weighted_residual, _ = fit_model(
            t[usable], observed[usable], half_width[usable])
        report['plotted_halfwidth_sensitivity'] = {
            'points': int(np.count_nonzero(usable)),
            'G_over_2pi_kHz': weighted_rate,
            'sum_squared_standardized_residuals': float(np.sum((weighted_residual/half_width[usable])**2)),
            'residual_degrees_of_freedom': int(np.count_nonzero(usable) - 1)
        }
    if sensitivity:
        # Small symmetric finite differences around published settings. These
        # numerical steps are not experimental uncertainty assignments.
        slopes = {}
        for parameter, nominal, step, display_scale in [
            ('initial_n', 0.05, 0.001, 1.0),
            ('t2_ms', 1.0, 0.02, 1.0),
            ('heating_per_ms', 0.020, 0.0005, 0.001)
        ]:
            minus = fit_model(t, observed, scale, calibration={parameter: nominal-step},
                              local_bracket=local)[0]
            plus = fit_model(t, observed, scale, calibration={parameter: nominal+step},
                             local_bracket=local)[0]
            name = 'heating_per_second' if parameter == 'heating_per_ms' else parameter
            slopes[name] = float(display_scale * (plus - minus) / (2*step))
        report['local_derivatives_fitted_rate_kHz_per_calibration_unit'] = slopes
    return report


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('csv', type=Path)
    parser.add_argument('--no-sensitivity', action='store_true')
    args = parser.parse_args()
    print(json.dumps(analyze(args.csv, not args.no_sensitivity), indent=2))
