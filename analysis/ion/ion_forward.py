"""Cheng et al. Fig. 2: forward solution from published frequencies, T2 and heating.
Units: milliseconds, radians per millisecond; no adjustments to experimental values.
The open-system curve uses the resonant rotating-wave Hamiltonian. Independently
the full, lossless, periodically driven Hamiltonian gives the quasienergy gap.
Run next to the inputs/ directory. Python 3, NumPy, SciPy.
"""
from pathlib import Path
import json
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import schur
from scipy.special import j1

ROOT = Path(__file__).resolve().parent
PUMP = 2*np.pi*300
G0 = 2*np.pi*1.92
U = 1.5

def operators(levels):
    a = np.diag(np.sqrt(np.arange(1, levels)), 1)
    identity = np.eye(levels)
    raise_spin = np.array([[0., 0.], [1., 0.]])
    pair = np.kron(raise_spin, a.T)
    exchange = np.kron(raise_spin, a)
    return pair, exchange + exchange.T, np.kron(np.eye(2),a), np.kron(np.diag([-1.,1.]),identity)

def exact_gap(levels, u=U):
    pair, exchange, _, _ = operators(levels)
    size = 2*levels
    def evolution(phase, values):
        drive = (G0/PUMP)*np.sin(u*np.sin(phase))
        positive = np.exp(1j*phase)*pair
        h = drive*(exchange+positive+positive.conj().T)
        return (-1j*h@values.reshape(size,size)).ravel()
    result = solve_ivp(evolution, (0.,2*np.pi), np.eye(size,dtype=complex).ravel(),
                       method="DOP853", atol=2e-13, rtol=2e-12)
    prop = result.y[:,-1].reshape(size,size)
    diag, modes = schur(prop, output='complex')
    weight = np.abs(modes[[0,levels+1],:])**2
    selected = np.argsort(weight.sum(axis=0))[-2:]
    rates = np.angle(np.diag(diag)[selected])*300/(2*np.pi)
    return {'levels':levels,'gap_kHz':float(np.ptp(rates)),
            'minimum_target_weight':float(weight.sum(axis=0)[selected].min()),
            'unitary_error':float(np.linalg.norm(prop.conj().T@prop-np.eye(size)))}

def open_curves(levels, times, u=U, *, pair_rate_khz=None, initial_n=0.05,
                t2_ms=1.0, heating_per_ms=0.020, detuning_khz=0.0):
    """Evolve the spin and motion with optional static spin detuning in cycles/ms."""
    pair, _, a, z = operators(levels)
    # The resonant Fourier coefficient is imaginary for the paper's sine modulation.
    rate = G0*j1(u) if pair_rate_khz is None else 2*np.pi*pair_rate_khz
    h = 1j*rate*(pair-pair.T) + np.pi*detuning_khz*z
    jumps = [(0.5/t2_ms,z), (heating_per_ms,a), (heating_per_ms,a.T)]
    loss = sum(g*(l.T@l) for g,l in jumps)
    def derivative(t, raw):
        rho = raw.reshape(h.shape)
        gain = sum(g*(l@rho@l.T) for g,l in jumps)
        return (-1j*(h@rho-rho@h)+gain-0.5*(loss@rho+rho@loss)).ravel()
    p = (initial_n/(1+initial_n))**np.arange(levels); p/=sum(p)
    rho0 = np.diag(np.r_[p,p*0]).astype(complex)
    solution = solve_ivp(derivative,(0.,max(times)),rho0.ravel(),t_eval=times,
                         method='DOP853',atol=2e-11,rtol=2e-10)
    states = solution.y.T.reshape(-1,2*levels,2*levels)
    pop=states.diagonal(axis1=1,axis2=2).real
    return np.column_stack([times, pop[:,levels:].sum(axis=1),pop@np.tile(np.arange(levels),2)])

if __name__=='__main__':
    from csv import DictReader
    from ion_audit import frequency
    with (ROOT/'inputs/fig2_all_phonons.csv').open() as fh:
        measurements=[dict(row, series='n_on') for row in DictReader(fh)]
    with (ROOT/'inputs/fig2_pair_check.csv').open() as fh:
        for row in DictReader(fh):
            central_spin = (float(row['Pe_min_from_raster']) + float(row['Pe_max_from_raster'])) / 2
            measurements.append(dict(t_ms=row['t_ms'], series='pe_on', value=central_spin))
    tm=json.loads((ROOT/'inputs/fig2_peak_check.json').read_text())['t_ms']
    times=np.unique(np.r_[np.linspace(0,2,501),tm,[float(r['t_ms']) for r in measurements]])
    out=open_curves(8,times); low=open_curves(6,times)
    gap_data=[exact_gap(n) for n in [4,6,8]]; on=out[np.isclose(times,tm)][0]
    check=out[:,1:]-low[:,1:]
    stats={'lossless_floquet':gap_data,'rwa_kHz':2*G0*j1(U)/(2*np.pi),
           'peak_sample':{'t_ms':tm,'predicted_Pe':on[1],'predicted_n':on[2]},
           'max_rwa_curve_change_n6_to_n8':float(abs(check).max())}
    for label,col in [('pe_on',1),('n_on',2)]:
        records = [r for r in measurements if r['series'] == label]
        sample_times = np.array([float(r['t_ms']) for r in records])
        measured = np.array([float(r['value']) for r in records])
        predicted = out[np.searchsorted(times, sample_times), col]
        stats[label+'_rms'] = float(np.sqrt(np.mean((measured-predicted)**2)))
        if label == 'n_on':
            # Apply the estimator used on the published data at exactly the same times.
            stats['fitted_forward_phonon_frequency_kHz'] = frequency(sample_times, predicted)
    np.savetxt(ROOT/'inputs/ion_forward.csv',out,header='t_ms,Pe,n_mean',comments='',delimiter=',')
    (ROOT/'inputs/ion_forward.json').write_text(json.dumps(stats,indent=2)+'\n')
    print(json.dumps(stats,indent=2))
