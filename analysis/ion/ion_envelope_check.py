"""Cycle-resolved check of the calibrated open-system prediction for Cheng Fig. 2.

Run next to ion_forward.py and the inputs/ folder in the ion analysis directory. Inputs are
the 30 phonon occupations, seven cap-recoverable spin observations, archived
fit settings and nominal forward trace. A cycle maximum over the observable
spin samples is a lower bound on the true peak, and a minimum over sampled
phonons is an upper bound on the true trough, apart from measurement error.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq, minimize_scalar
from scipy.stats import f as f_distribution

from ion_forward import open_curves


def read_table(path):
    return np.genfromtxt(path, delimiter=',', names=True)


def decay_profile_sse(times, observed, decay, frequency_interval):
    """Profile over the offset, sine/cosine amplitudes and frequency."""
    def residual_sum(frequency):
        phase = 2 * np.pi * frequency * times
        envelope = np.exp(-decay * times)
        design = np.column_stack((np.ones_like(times),
                                  envelope * np.cos(phase), envelope * np.sin(phase)))
        amplitudes = np.linalg.lstsq(design, observed, rcond=None)[0]
        residual = observed - design @ amplitudes
        return float(residual @ residual)

    result = minimize_scalar(residual_sum, method='bounded', bounds=frequency_interval,
                             options={'xatol': 1e-11})
    return float(result.fun)


def cycle_extremum(cycle, model, times, observations, halfbars, maximize,
                    period, simulation_end):
    center = (cycle - 0.5 if maximize else cycle) * period
    left = max(0., center-period/2)
    right = min(simulation_end, center+period/2)
    in_window = np.flatnonzero((times >= left) & (times <= right))
    if not len(in_window):
        raise ValueError(f'Cycle {cycle} has no measured samples in its window.')
    choose = np.argmax if maximize else np.argmin
    index = in_window[choose(observations[in_window])]
    direction = -1. if maximize else 1.
    optimum = minimize_scalar(lambda t: direction*model(t), method='bounded',
                              bounds=(left, right), options={'xatol': 1e-9})
    return {
        'window_ms': [float(left), float(right)],
        'model_extremum_time_ms': float(optimum.x),
        'model_extremum': float(model(optimum.x)),
        'sample_time_ms': float(times[index]), 'sample_value': float(observations[index]),
        'sample_plotted_halfwidth': float(halfbars[index]),
        'number_of_observations_in_window': len(in_window),
    }


def analyze(inputs):
    phonon = read_table(inputs/'fig2_all_phonons.csv')
    spin = read_table(inputs/'fig2_pair_check.csv')
    forward = read_table(inputs/'ion_forward.csv')
    model_fit = json.loads((inputs/'ion_model_fit.json').read_text())
    calibrated = json.loads((inputs/'ion_forward.json').read_text())
    empirical = json.loads((inputs/'ion_rate_uncertainty.json').read_text())
    full = empirical['complete_figure']['fits']['equal_free_phase']
    spin_value = (spin['Pe_min_from_raster'] + spin['Pe_max_from_raster'])/2
    # The published per-spin whisker can be recovered from the archived sum.
    # At index 18, the remaining raster uncertainty in its half-width is 0.00014.
    by_marker = {int(row['marker_index']): row['halfbar'] for row in phonon}
    spin_width = spin['sum_of_plotted_halfbars_min'] - [
        by_marker[int(i)] for i in spin['marker_index']
    ]
    grid = forward['t_ms']
    recalculated = open_curves(8, grid, pair_rate_khz=model_fit['fitted_G_over_2pi_kHz'])
    curves = {
        'nominal': (forward['Pe'], forward['n_mean']),
        'equal_weight_G_refit': (recalculated[:, 1], recalculated[:, 2]),
    }
    # Restrict both envelope comparisons to the observed/modelled time interval.
    last = float(min(grid.max(), phonon['t_ms'].max()))
    period = 1/calibrated['rwa_kHz']
    comparisons = {}
    for name, (pe, n_mean) in curves.items():
        spin_model, phonon_model = CubicSpline(grid, pe), CubicSpline(grid, n_mean)
        rows = []
        for cycle in range(1, 5):
            peak = cycle_extremum(cycle, spin_model, spin['t_ms'], spin_value,
                                  spin_width, True, period, last)
            trough = cycle_extremum(cycle, phonon_model, phonon['t_ms'], phonon['value'],
                                    phonon['halfbar'], False, period, last)
            rows.append({'cycle': cycle, 'spin_peak': peak, 'phonon_trough': trough})
        comparisons[name] = {
            'cycles': rows,
            'spin_rms_at_seven_recoverable_times': float(np.sqrt(
                np.mean((spin_model(spin['t_ms']) - spin_value)**2))),
            'phonon_rms_at_all_thirty_times': float(np.sqrt(
                np.mean((phonon_model(phonon['t_ms']) - phonon['value'])**2))),
        }
    # Check that the grouping does not rely on the 5.1% frequency difference.
    # Both frequency window choices include the same measured extrema, including cycle 4.
    for row in comparisons['nominal']['cycles']:
        cycle = row['cycle']
        for measure, times, data, widths, model, maximize in [
            ('spin_peak', spin['t_ms'], spin_value, spin_width,
             CubicSpline(grid, forward['Pe']), True),
            ('phonon_trough', phonon['t_ms'], phonon['value'], phonon['halfbar'],
             CubicSpline(grid, forward['n_mean']), False)
        ]:
            alternate = cycle_extremum(cycle, model, times, data, widths, maximize,
                                       1/full['f_kHz'], last)
            if not np.isclose(alternate['sample_time_ms'], row[measure]['sample_time_ms']):
                raise ValueError('Extremum selection changes with frequency window.')

    decay = full['parameters'][2]
    residual_sum = full['sum_squared_residuals']
    dof = full['nominal_residual_df']
    limit = residual_sum*(1+f_distribution.ppf(0.95, 1, dof)/dof)
    interval = (full['f_kHz']-0.3, full['f_kHz']+0.3)

    def profile(gamma):
        return decay_profile_sse(phonon['t_ms'], phonon['value'], gamma, interval)

    upper_decay = brentq(lambda gamma: profile(gamma)-limit, decay, 2.)
    zero_decay_residual_sum = profile(0.)
    lo_decay = 0. if zero_decay_residual_sum <= limit else brentq(
        lambda gamma: profile(gamma)-limit, 0., decay)
    weighted = model_fit['plotted_halfwidth_sensitivity']
    return {
        'cycle_definition': (
            'For cycle k=1..4 compare a model extremum anywhere in the expected cycle to '
            'the largest recoverable spin observation or smallest observed phonon occupation. '
            'Spin windows center on (k-1/2)P, phonon windows on kP, each with half-width P/2 '
            'and cropped to the available trace. P=1/f_nominal; with P=1/f_empirical the '
            'same observed extrema are selected. Times are ms. Model extrema use cubic '
            'interpolation of the numerical trace at spacing no larger than 0.004 ms. '
            'Incomplete spin coverage permits larger measured peaks at omitted times.'
        ),
        'comparisons': comparisons,
        'weighted_open_system_fit': {
            'G_over_2pi_kHz': weighted['G_over_2pi_kHz'],
            'halfwidth_standardized_residual_sum': weighted['sum_squared_standardized_residuals'],
            'nominal_residual_degrees_of_freedom': weighted['residual_degrees_of_freedom'],
            'interpretation': ('These are chi-squared and its degrees of freedom only if the '
                               'published half-widths are independent one-standard-error '
                               'uncertainties and the expectation model is correct.')
        },
        'empirical_decay': {
            'gamma_per_ms': decay, 'conditional_95_percent_F_profile_per_ms':
            [float(lo_decay), float(upper_decay)],
            'zero_decay_sum_of_squared_residuals': zero_decay_residual_sum,
            'best_fit_sum_of_squared_residuals': residual_sum,
            'assumptions': ('Approximate nonlinear F-profile, independent Gaussian errors '
                            'of unknown common scale and an adequate oscillatory mean. '
                            'The decay coefficient is bounded below by zero. A confidence '
                            'region can include zero; the central value does not establish a '
                            'long spin coherence time.')
        },
    }


if __name__ == '__main__':
    base = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--inputs', type=Path, default=base/'inputs')
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    report = analyze(args.inputs)
    destination = args.output if args.output is not None else args.inputs/'ion_envelope_check.json'
    destination.write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')
    for row in report['comparisons']['nominal']['cycles']:
        peak, low = row['spin_peak'], row['phonon_trough']
        print(f"Cycle {row['cycle']}: spin {peak['model_extremum']:.3f} model, "
              f"{peak['sample_value']:.3f} sampled; phonon {low['model_extremum']:.3f} model, "
              f"{low['sample_value']:.3f} sampled")
    print('Empirical decay (/ms):', report['empirical_decay'])
