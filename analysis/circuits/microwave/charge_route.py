"""Charge-only alternative for the zero-DC-flux stabilization bias of Lu et al.

This assesses which on-chip stray voltage a rival explanation would require.
Its drive amplitude is constructed, not inferred from an independent calibration.
Ordinary frequencies (energies / h) are expressed in MHz.
"""
import json
from pathlib import Path

import numpy as np
from scipy.linalg import block_diag, eigh
from scipy.optimize import root, minimize_scalar
from threadpoolctl import threadpool_limits

ROOT = Path(__file__).resolve().parent
FQ, FR, ALPHA = 4343., 5439., -188.
J = float(np.loadtxt(ROOT / "lu_fig2b_exchange.csv", delimiter=",", skiprows=1)[0, 1])
# Match the reported dressed one-excitation frequencies when the drive is off.
DELTA = np.sqrt((FR-FQ)**2 - 4*J**2)
BARE_Q, BARE_R = (FR+FQ-DELTA)/2, (FR+FQ+DELTA)/2


def operators(q_levels, cavity_levels):
    b = np.kron(np.diag(np.sqrt(np.arange(1, q_levels)), 1), np.eye(cavity_levels))
    a = np.kron(np.eye(q_levels), np.diag(np.sqrt(np.arange(1, cavity_levels)), 1))
    nq, nr = b.T @ b, a.T @ a
    h_idle = (BARE_Q*nq + BARE_R*nr + ALPHA/2*((nq@nq)-nq)
              + J*(a.T@b + b.T@a))
    return b, nq+nr, h_idle


def floquet(ham, high, frequency, pairs):
    # RWA static component and the counter-rotating part oscillating at 2*f_drive.
    n = len(ham)
    sidebands = np.arange(-pairs, pairs+1)
    full = block_diag(*[ham + 2*frequency*m*np.eye(n) for m in sidebands])
    for i in range(2*pairs):
        s = slice(i*n, (i+1)*n)
        t = slice((i+1)*n, (i+2)*n)
        full[t, s], full[s, t] = high, high.T
    return full


def qubit_modes(fd, epsilon, q_levels, pairs):
    b, number, h_idle = operators(q_levels, 1)
    hrwa = h_idle - fd*number + epsilon*(b+b.T)
    _, vrwa = eigh(hrwa)
    ref = vrwa[:, [-1, -2]]
    full = floquet(hrwa, epsilon*b.T, fd, pairs)
    vals, vectors = eigh(full)
    central = vectors[pairs*q_levels:(pairs+1)*q_levels]
    i, j = np.argmax(abs(ref.T @ central)**2, axis=1)
    modes = vectors[:, [i, j]].reshape(2*pairs+1, q_levels, 2)
    return vals[[i, j]], modes, b


def conditions(fd, epsilon, q_levels, pairs):
    values, modes, b = qubit_modes(fd, epsilon, q_levels, pairs)
    # Static exchange moves one quantum to the cavity while acting with b on the
    # driven atom. Sum the matrix element over all Fourier components.
    g = J * np.einsum("mi,ij,mj->", modes[:, :, 1], b, modes[:, :, 0])
    resonance_error = values[1] - values[0] + BARE_R - fd
    return resonance_error, abs(g)-.5


def full_gap(fd, epsilon, q_levels, cavity_levels, pairs):
    q_e, q_modes, _ = qubit_modes(fd, epsilon, q_levels, pairs)
    b, number, idle = operators(q_levels, cavity_levels)
    h = floquet(idle-fd*number+epsilon*(b+b.T), epsilon*b.T, fd, pairs)
    # Only eigenvalues near the resonant doublet are required.
    energies, vectors = eigh(h, subset_by_value=(q_e[0]-45., q_e[0]+45.))
    refs = np.zeros((2*pairs+1, q_levels, cavity_levels, 2))
    refs[:, :, 0, 0] = q_modes[:, :, 0]
    refs[:, :, 1, 1] = q_modes[:, :, 1]
    weights = np.sum((refs.reshape(-1, 2).T@vectors)**2, axis=0)
    i, j = np.argsort(weights)[-2:]
    return float(abs(energies[i]-energies[j]))


def run():
    result = {"idle_transmon_MHz": FQ, "idle_cavity_MHz": FR, "alpha_MHz": ALPHA,
              "zero_flux_exchange_MHz": J,
              "drive_definition": "H_charge/h = 2 epsilon cos(2 pi f_d t) (b+b†)"}
    for q_levels, pairs in [(10, 0), (10, 1), (10, 2), (12, 2)]:
        sol = root(lambda x: conditions(*x, q_levels, pairs), (4846., 313.), tol=1e-10)
        if not sol.success:
            raise ValueError(sol.message)
        fd, eps = sol.x
        stat = {"resonance_before_exchange_correction_MHz": fd, "epsilon_MHz": eps,
                "equivalent_weak_on_resonance_Rabi_MHz": 2*eps,
                "shift_relative_to_bare_frequency_sum_MHz": 2*fd - (FQ+FR)}
        if (q_levels, pairs) == (12, 2):
            opt = minimize_scalar(lambda d: full_gap(fd+d, eps, q_levels, 4, pairs),
                                  bounds=(-2., 2.), method="bounded", options={"xatol": 1e-8})
            stat["full_minimum_gap_MHz"] = opt.fun
            stat["full_resonance_MHz"] = fd + opt.x
            stat["full_gap_with_5_cavity_levels_MHz"] = full_gap(fd+opt.x, eps, q_levels, 5, pairs)
        result[f"qlevels_{q_levels}_floquet_pairs_{pairs}"] = stat
    report = json.dumps(result, indent=2)
    (ROOT / "charge_results.json").write_text(report + "\n")
    print(report)


if __name__ == "__main__":
    with threadpool_limits(1):
        run()
