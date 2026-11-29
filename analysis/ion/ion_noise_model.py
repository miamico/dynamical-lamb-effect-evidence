"""Test Cheng Fig. 2 with Ramsey-calibrated white or quasistatic spin noise.

The Gaussian hypothesis treats the spin detuning as constant for a single
shot. Its distribution gives exp[-(t/T_R)^2] Ramsey contrast with angular
standard deviation sqrt(2)/T_R. The nominal T_R is 1 ms. The white model
instead matches an exponential Ramsey decay. Both use the reported thermal
preparation and heating. Only G is fitted in each fixed-noise comparison.
The 30 motion points determine G; the seven digitizable spin points are
withheld from fitting. A second test fits the earlier half of the motion data
and predicts the later half. Time is in ms and cyclic frequencies in kHz.
"""
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, minimize_scalar
from scipy.special import j1
from scipy.stats import f as f_distribution

from ion_forward import open_curves
from ion_model_fit import read_data

ROOT = Path(__file__).resolve().parent
FIGURES = ROOT.parents[1] / "paper" / "figures"
RAMSEY_TIME_MS = 1.0
SIGMA_KHZ = np.sqrt(2)/(2*np.pi*RAMSEY_TIME_MS)
NOMINAL_G_KHZ = 1.92*j1(1.5)
NODES, WEIGHTS = np.polynomial.hermite_e.hermegauss(11)
WEIGHTS /= WEIGHTS.sum()


def white(times, rate, levels=8):
    return open_curves(levels, times, pair_rate_khz=rate)


def slow(times, rate, sigma_khz=SIGMA_KHZ, levels=8):
    if sigma_khz == 0:
        return open_curves(levels, times, pair_rate_khz=rate, t2_ms=np.inf)
    # Spin and number populations are even in detuning. Flipping its sign
    # sends H to -H*, hence simply conjugates the density matrix. Combine
    # weights on the two symmetric nodes of the supplied 11-node quadrature.
    result = np.zeros((len(times), 3))
    for x, weight in zip(NODES, WEIGHTS):
        if x < 0:
            continue
        weight = weight if x == 0 else 2*weight
        result += weight*open_curves(levels, times, pair_rate_khz=rate, t2_ms=np.inf,
                                     detuning_khz=sigma_khz*x)
    result[:, 0] = times
    return result


def rms(residual):
    return float(np.sqrt(np.mean(residual**2)))


def fit_rate(model, times, observed, **settings):
    def sse(rate):
        residual = model(times, rate, **settings)[:, 2] - observed
        return float(residual @ residual)

    best = minimize_scalar(sse, method='bounded', bounds=(0.9, 1.15), options={'xatol': 1e-7})
    if not best.success:
        raise RuntimeError(best.message)
    return float(best.x), sse


def summarize(model, t, n, half, t_spin, p_spin, **settings):
    rate, sse = fit_rate(model, t, n, **settings)
    residual = model(t, rate, **settings)[:, 2] - n
    spin_residual = model(t_spin, rate, **settings)[:, 1] - p_spin
    dof = len(t)-1
    limit = sse(rate)*(1 + f_distribution.ppf(0.95, 1, dof)/dof)
    interval = [brentq(lambda x: sse(x)-limit, *bracket)
                for bracket in [(rate-0.08, rate), (rate, rate+0.08)]]
    early = t < 1.
    early_rate, _ = fit_rate(model, t[early], n[early], **settings)
    early_curve = model(t, early_rate, **settings)[:, 2]
    return {
        'G_over_2pi_kHz': rate,
        'profile_95_interval_kHz': interval,
        'offset_from_nominal': float(rate/NOMINAL_G_KHZ-1),
        'rms_phonons': rms(residual),
        'sum_squared_standardized_residuals': float(np.sum((residual/half)**2)),
        'rms_spin_held_out': rms(spin_residual),
        'motion_count': len(t),
        'held_out_spin_count': len(t_spin),
        'early_fit_G_over_2pi_kHz': early_rate,
        'early_training_count_t_below_1_ms': int(early.sum()),
        'late_prediction_count_t_at_least_1_ms': int((~early).sum()),
        'rms_early_phonons_from_early_fit': rms(early_curve[early]-n[early]),
        'rms_late_phonons_from_early_fit': rms(early_curve[~early]-n[~early]),
    }


def sigma_profile(t, n):
    grid = np.linspace(0., 0.8, 17)
    rates, sses = [], []
    for width in grid:
        rate, loss = fit_rate(slow, t, n, sigma_khz=width, levels=6)
        rates.append(rate)
        sses.append(loss(rate))
    rates, sses = np.asarray(rates), np.asarray(sses)
    dof = len(t)-2
    limit = sses.min()*(1 + f_distribution.ppf(0.95, 1, dof)/dof)
    accepted = sses <= limit
    return {
        'sigma_kHz_best': float(grid[np.argmin(sses)]),
        'sigma_kHz_95_range': [float(min(grid[accepted])), float(max(grid[accepted]))],
        'G_over_2pi_kHz_over_range': [float(min(rates[accepted])), float(max(rates[accepted]))],
        'phonon_levels': 6,
        'sigma_grid_step_kHz': 0.05,
        'conditional_F_threshold_sse': float(limit),
        'nominal_residual_degrees_of_freedom': dof,
        'grid': [{'sigma_kHz': float(width), 'G_over_2pi_kHz': float(rate),
                  'phonon_sse': float(loss), 'inside_threshold': bool(ok)}
                 for width, rate, loss, ok in zip(grid, rates, sses, accepted)],
        'range_interpretation': (
            'Extremes of the admitted tested grid points, without interpolation. G range '
            'tracks the optimized G values on that grid, rather than a joint confidence '
            'interval for G. Zero is a parameter boundary. The fixed 11-node quadrature, '
            'six-level cutoff, assumed residual model and finite grid specify this diagnostic.'
        )
    }


def figure(t, n, half, spin, rates):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False,
                         'font.family': 'DejaVu Sans', 'axes.labelcolor': '#243947',
                         'text.color': '#243947', 'xtick.color': '#243947', 'ytick.color': '#243947',
                         'pdf.fonttype': 42})
    grid = np.linspace(0, 2, 401)
    markov = white(grid, rates['white'])
    static = slow(grid, rates['slow'])
    output = np.column_stack((grid, markov[:, 1:], static[:, 1:]))
    np.savetxt(ROOT/'inputs/ion_noise_model_curves.csv', output, delimiter=',', comments='',
               header='t_ms,white_Pe,white_n,slow_Pe,slow_n')
    fig, axes = plt.subplots(2, 1, figsize=(4.25, 4.65), sharex=True)
    for axis, column, label in zip(axes, [2, 1], ['Mean phonon number', 'Spin excitation $P_e$']):
        axis.plot(grid, markov[:, column], '--', color='#78777c', lw=1.4, label='White dephasing')
        axis.plot(grid, static[:, column], color='#216477', lw=1.65, label='Quasistatic detuning')
        axis.set_ylabel(label)
        axis.set_ylim(-0.045, 1.27 if column == 2 else 1.04)
        axis.set_yticks([0, 0.25, 0.50, 0.75, 1.00])
        axis.grid(axis='y', color='#dce3e5', lw=0.65)
        axis.set_axisbelow(True)
    axes[0].errorbar(t, n, yerr=half, fmt='o', ms=3.4, color='#a34824', lw=0.8, capsize=1.65,
                     label='Cheng Fig. 2')
    axes[1].errorbar(spin[0], spin[1], yerr=spin[2], fmt='s', ms=3.7, color='#a34824',
                     lw=0.8, capsize=1.65)
    axes[0].set_title('a   Fit to 30 phonon measurements', loc='left',
                      fontsize=9.5, fontweight='bold')
    axes[1].set_title('b   Prediction for seven spin measurements', loc='left',
                      fontsize=9.5, fontweight='bold')
    axes[1].set_xlabel('Evolution time (ms)')
    axes[1].set_xticks(np.linspace(0, 2, 5))
    axes[1].set_xlim(-0.025, 2.025)
    fig.legend(*axes[0].get_legend_handles_labels(), loc='lower center', ncol=2,
               columnspacing=1.4, frameon=False, fontsize=8.5)
    fig.tight_layout(rect=(0, 0.08, 1, 1), h_pad=1.1)
    fig.savefig(FIGURES / 'ion_noise_model.png', dpi=220)
    fig.savefig(FIGURES / 'ion_noise_model.pdf')
    plt.close(fig)


if __name__ == '__main__':
    t, n, half = read_data(ROOT/'inputs/fig2_all_phonons.csv')
    pairs = np.genfromtxt(ROOT/'inputs/fig2_pair_check.csv', delimiter=',', names=True)
    p_spin = (pairs['Pe_min_from_raster'] + pairs['Pe_max_from_raster'])/2
    spin_half = pairs['sum_of_plotted_halfbars_min'] - half[np.searchsorted(t, pairs['t_ms'])]
    report = {
        'sigma_kHz_from_T2': float(SIGMA_KHZ),
        'Ramsey_1e_time_ms': RAMSEY_TIME_MS,
        'conditional_profile_interpretation': (
            'The fixed-noise G intervals use a one-parameter nonlinear F profile with '
            'independent Gaussian residuals of unknown common variance. Assumptions also '
            'include the specific noise law, known calibrations and adequate mean response. '
            'Error-bar-normalized sums use the published graphical half-widths as scales. '
            'The spin data were excluded from fitting but their readout can share errors '
            'with the motion. Their seven recoverable markers favor large spin probabilities.'
        ),
        'white_dephasing_eq7': summarize(white, t, n, half, pairs['t_ms'], p_spin),
        'slow_detuning_noise': summarize(slow, t, n, half, pairs['t_ms'], p_spin),
        'zero_width_no_spin_dephasing': summarize(slow, t, n, half, pairs['t_ms'], p_spin,
                                                  sigma_khz=0.),
        'slow_noise_sigma_profile': sigma_profile(t, n),
    }
    (ROOT/'inputs/ion_noise_model.json').write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')
    print(json.dumps(report, indent=2))
    figure(t, n, half, (pairs['t_ms'], p_spin, spin_half),
           {'white': report['white_dephasing_eq7']['G_over_2pi_kHz'],
            'slow': report['slow_detuning_noise']['G_over_2pi_kHz']})
