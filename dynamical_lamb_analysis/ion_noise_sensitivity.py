"""Illustrate how two Ramsey-compatible noise assumptions affect Cheng Fig. 2.

The white-dephasing model is the calibrated benchmark in ion_forward.py. A
hypothetical run-to-run spin detuning stays fixed throughout a driven shot.
For Gaussian detuning, Ramsey coherence is exp[-sigma**2*t**2/2]; sigma =
sqrt(2)/T_R therefore gives 1/e at T_R. Cheng et al. give the Ramsey time
without a noise spectrum or published decay shape. The no-spin-dephasing
reference keeps heating and the initial thermal mixture. Fit only the pair
coupling to all 30 phonon occupations, with equal weight.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from numpy.polynomial.hermite import hermgauss
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize_scalar

from ion_forward import open_curves, operators


def quasistatic_curve(times, rate, sigma, *, order=13, levels=8,
                      initial_n=0.05, heating_per_ms=0.020):
    """Average Lindblad evolution over fixed detunings. Time in ms, rate in kHz."""
    if sigma == 0:
        return open_curves(levels, times, pair_rate_khz=rate, initial_n=initial_n,
                           heating_per_ms=heating_per_ms, t2_ms=np.inf)[:, 1:]

    nodes, weights = hermgauss(order)
    # For the purely imaginary pair coupling, negating the detuning negates
    # the complex conjugate of H. Both signs give conjugate density matrices,
    # hence identical diagonal populations for this real initial state.
    mask = nodes >= 0
    detunings = np.sqrt(2)*sigma*nodes[mask]
    weights = np.where(nodes[mask] == 0, 1, 2)*weights[mask]/np.sqrt(np.pi)

    pair, _, a, z = operators(levels)
    pair_matrix = 1j*2*np.pi*rate*(pair-pair.T)
    hamiltonians = pair_matrix[None, :, :] + 0.5*detunings[:, None, None]*z
    loss = heating_per_ms*(a.T@a + a@a.T)
    thermal = (initial_n/(1+initial_n))**np.arange(levels)
    thermal /= thermal.sum()
    rho0 = np.diag(np.r_[thermal, np.zeros(levels)]).astype(complex)
    initial = np.broadcast_to(rho0, hamiltonians.shape).copy()

    def derivative(t, raw):
        rho = raw.reshape(hamiltonians.shape)
        heating = heating_per_ms*(a@rho@a.T + a.T@rho@a)
        commutator = hamiltonians@rho - rho@hamiltonians
        return (-1j*commutator + heating - 0.5*(loss@rho + rho@loss)).ravel()

    solved = solve_ivp(derivative, (0., max(times)), initial.ravel(), t_eval=times,
                       method='DOP853', atol=2e-10, rtol=2e-9)
    if not solved.success:
        raise RuntimeError(solved.message)
    states = solved.y.T.reshape(len(times), *hamiltonians.shape)
    diagonal = states.diagonal(axis1=2, axis2=3).real
    averaged = np.einsum('q,tqi->ti', weights, diagonal)
    return np.column_stack([averaged[:, levels:].sum(axis=1),
                            averaged @ np.tile(np.arange(levels), 2)])


def cycle_extrema(times, trace, period, sign):
    spline = CubicSpline(times, trace)
    values = []
    for cycle in range(1, 5):
        center = (cycle-0.5 if sign == -1 else cycle)*period
        lo, hi = max(0., center-period/2), min(max(times), center+period/2)
        opt = minimize_scalar(lambda t: sign*spline(t), bounds=(lo, hi), method='bounded')
        values.append(float(spline(opt.x)))
    return values


def check_scenario(sigma, nominal_rate, time_n, phonons, phonon_halfwidth, time_pe, spin, order):
    def loss(rate):
        curve = quasistatic_curve(time_n, rate, sigma, order=order)
        return float(np.sum((curve[:, 1]-phonons)**2))

    # A coarse scan brackets the main population-frequency peak represented in the data.
    candidates = np.linspace(0.8, 1.25, 10)
    j = int(np.argmin([loss(rate) for rate in candidates]))
    if not 0 < j < len(candidates)-1:
        raise ValueError('The data chose a frequency outside the expected fitting band.')
    fitted = minimize_scalar(loss, bounds=(candidates[j-1], candidates[j+1]),
                             method='bounded', options={'xatol': 2e-8})
    grid = np.unique(np.r_[np.linspace(0, 2, 501), time_n, time_pe])
    period = 1/(2*nominal_rate)
    results = []
    for rate in [nominal_rate, float(fitted.x)]:
        curve = quasistatic_curve(grid, rate, sigma, order=order)
        residual_n = curve[np.searchsorted(grid, time_n), 1] - phonons
        residual_spin = curve[np.searchsorted(grid, time_pe), 0] - spin
        results.append({
            'G_over_2pi_kHz': rate,
            'rms_over_30_phonon_samples': float(np.sqrt(np.mean(residual_n**2))),
            'rms_over_7_recoverable_spin_samples': float(np.sqrt(np.mean(residual_spin**2))),
            'peak_Pe_by_cycle': cycle_extrema(grid, curve[:, 0], period, -1),
            'min_n_by_cycle': cycle_extrema(grid, curve[:, 1], period, 1),
            'sum_squared_phonon_residuals_over_plotted_halfwidths': float(
                np.sum((residual_n/phonon_halfwidth)**2)),
        })
    out = {'nominal_G': results[0], 'G_fitted_to_30_phonon_samples': results[1]}
    if sigma:
        more = quasistatic_curve(grid, float(fitted.x), sigma, order=order+6)
        low = quasistatic_curve(grid, float(fitted.x), sigma, order=order, levels=6)
        out['increase_quadrature_order_by_6_max_trace_change'] = float(abs(curve-more).max())
        out['cutoff_8_to_6_max_trace_change'] = float(abs(curve-low).max())
    return out


def analyze(inputs, order):
    phonon = np.genfromtxt(inputs/'fig2_all_phonons.csv', delimiter=',', names=True)
    pairs = np.genfromtxt(inputs/'fig2_pair_check.csv', delimiter=',', names=True)
    spin = 0.5*(pairs['Pe_min_from_raster']+pairs['Pe_max_from_raster'])
    model = json.loads((inputs/'ion_model_fit.json').read_text())
    nominal = model['nominal_G_over_2pi_kHz']
    report = {
        'notes': ('Illustrative changes to the noise model with no change to reported '
                  'initial mean 0.05, heating 20 phonons/s, or nominal drive. Only G '
                  'is fitted in the adjusted-rate comparison. No driven dephasing or '
                  'noise spectrum is inferred; model residuals include readout uncertainty.'),
        'gaussian_quadrature_order': order,
        'gaussian_Ramsey_1e_time_ms': 1.,
        'gaussian_detuning_sigma_radians_per_ms': float(np.sqrt(2.)),
    }
    for name, sigma in [('no_spin_dephasing', 0.), ('quasistatic_gaussian_detuning', np.sqrt(2.))]:
        report[name] = check_scenario(sigma, nominal, phonon['t_ms'], phonon['value'],
                                      phonon['halfbar'], pairs['t_ms'], spin, order)
    return report


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--inputs', type=Path, default=Path(__file__).resolve().parent/'inputs')
    parser.add_argument('--order', type=int, default=13,
                        help='Odd Gauss-Hermite quadrature order for static detuning.')
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    if args.order < 5 or args.order % 2 != 1:
        parser.error('Use an odd Gauss-Hermite quadrature order of 5 or larger.')
    results = analyze(args.inputs, args.order)
    path = args.output if args.output is not None else args.inputs/'ion_noise_sensitivity.json'
    path.write_text(json.dumps(results, indent=2, allow_nan=False)+'\n')
    for name in ['no_spin_dephasing', 'quasistatic_gaussian_detuning']:
        print(name, results[name]['G_fitted_to_30_phonon_samples'])
