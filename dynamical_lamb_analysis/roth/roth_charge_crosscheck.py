"""Native-charge weak-drive counterexample for the flux-driven tunable bus.

This optional cross-check uses a fixed charge basis. It assumes three isolated
symmetric, charge-neutral transmons coupled capacitively, the table's local
01 splittings and anharmonicities, and a flux drive of the Josephson energy
of the bus. It does not fit traces or infer the actual pump amplitudes.
"""

import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigh, eigh_tridiagonal
from scipy.optimize import root
from threadpoolctl import threadpool_limits


def isolated(frequency, alpha, levels=5, maximum_charge=20):
    charge = np.arange(-maximum_charge, maximum_charge + 1, dtype=float)
    neighbor = np.ones_like(charge[1:])

    def levels_for(parameters, nlevels, vectors):
        ec, ej = parameters
        return eigh_tridiagonal(4 * ec * charge ** 2, -.5 * ej * neighbor,
                                eigvals_only=not vectors, select='i',
                                select_range=(0, nlevels - 1))

    def calibration(parameters):
        states = levels_for(parameters, 3, False)
        transition = np.diff(states)
        return (transition[0] - frequency, np.diff(transition)[0] - alpha)

    guess = [-alpha, (frequency - alpha) ** 2 / (-8 * alpha)]
    fit = root(calibration, guess, tol=1e-11)
    assert np.max(np.abs(calibration(fit.x))) < 1e-9
    energy, vectors = levels_for(fit.x, levels, True)
    cos_phi = np.diag(.5 * neighbor, 1) + np.diag(.5 * neighbor, -1)
    n = vectors.T @ (charge[:, None] * vectors)
    cos = vectors.T @ cos_phi @ vectors
    if n[0, 1] < 0:
        phases = (-1.) ** np.arange(levels)
        n = phases[:, None] * n * phases[None, :]
        cos = phases[:, None] * cos * phases[None, :]
    return energy - energy[0], n, cos, fit.x


def calculate(fbus, nlevels=5, maximum_charge=20):
    dims = (nlevels,) * 3
    modes = [isolated(f, a, nlevels, maximum_charge) for f, a in
             [(4.420, -.349), (4.997, -.330), (fbus, -.260)]]
    couplings = [.116, .118]

    def lift(local, which):
        ops = [np.eye(d) for d in dims]
        ops[which] = local
        return np.kron(np.kron(ops[0], ops[1]), ops[2])

    H = sum(lift(np.diag(mode[0]), k) for k, mode in enumerate(modes))
    bus_n = modes[2][1]
    for i, g in enumerate(couplings):
        qi = modes[i][1]
        H += (g / (qi[0, 1] * bus_n[0, 1]) *
              lift(qi, i) @ lift(bus_n, 2))

    # Cosine drive is normalized to a unit local |0>-|1> frequency change.
    bus_cos = modes[2][2]
    disp = (bus_cos - bus_cos[0, 0] * np.eye(nlevels)) / (bus_cos[1, 1] - bus_cos[0, 0])
    all_bus_drives = [lift(D, 2) for D in [np.diag(np.diag(disp)), disp]]
    energy, vec = eigh(H)
    bare_labels = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (1, 1, 0)]
    bare = np.ravel_multi_index(np.array(bare_labels).T, dims)
    idx = abs(vec[bare]).argmax(axis=1)
    assert len(set(idx)) == 4
    states = vec[:, idx] * np.sign(vec[bare, idx])
    g, one, two, both = states.T
    matrix = np.array([[one @ W @ two, both @ W @ g] for W in all_bus_drives])
    return dict(fbus=fbus, cutoff=(nlevels, maximum_charge),
                isolated_EC_EJ=[mode[3].tolist() for mode in modes],
                overlaps=(vec[bare, idx] ** 2).tolist(),
                diagonal_only_and_full_charge_rows=matrix.tolist(),
                ratios=np.abs(matrix[:, 0] / matrix[:, 1]).tolist(),
                relative_offdiagonal_pair_amplitude=matrix[1, 1]/matrix[0, 1]-1,
                bare_bus_abs_02_normalized_flux=abs(disp[0, 2]),
                pair_and_exchange_frequencies=[energy[idx[3]]-energy[idx[0]],
                                               energy[idx[2]]-energy[idx[1]]])


if __name__ == '__main__':
    base = Path(__file__).resolve().parent
    with threadpool_limits(1):
        result = [calculate(fbus, levels, cutoff) for fbus in
                  [6.006 * np.sqrt(np.cos(np.pi * .108)), 6.006]
                  for levels, cutoff in [(4, 16), (5, 16), (6, 20), (7, 24)]]
    print(json.dumps(result, indent=2))
    (base / 'roth_charge_crosscheck.json').write_text(json.dumps(result, indent=2)+'\n')
