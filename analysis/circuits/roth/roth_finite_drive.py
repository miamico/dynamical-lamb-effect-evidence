"""Optional finite-amplitude Floquet check of the two proposed Roth drive operators.

Project Eq. (A1) onto a parity sector, take the full flux waveform of Eq. (2),
and numerically minimize the target Floquet avoided-crossing gap. That gap is
the ideal resonant probability oscillation frequency for a constant envelope.
This is a model check, without a refit of the device's two transfer calibrations.
"""

import json
from contextlib import nullcontext
from pathlib import Path

import numpy as np
from scipy.linalg import eig, eigh
from scipy.optimize import minimize_scalar

from roth_squeezing import (ANHARM, BIAS, COUPLING, QUBIT_FREQ, TABLE_FC,
                            mode_operator, threadpool_limits)


ROOT = Path(__file__).resolve().parent


class FloquetDoublet:
    def __init__(self, gate, dims, delta, kappa, steps):
        self.steps = steps
        fc = TABLE_FC * np.sqrt(abs(np.cos(np.pi * BIAS)))
        modes = [mode_operator(dims, i) for i in range(3)]
        labels = [(1, 0, 0), (0, 1, 0)] if gate == "iSWAP" else [
            (0, 0, 0), (1, 1, 0)]
        parity = sum(labels[0]) % 2
        coordinates = np.indices(dims).reshape(3, -1).T
        sector = np.flatnonzero(np.sum(coordinates, axis=1) % 2 == parity)
        ix = np.ix_(sector, sector)
        diagonal = np.zeros(len(sector))
        for i, (freq, alpha) in enumerate(zip([*QUBIT_FREQ, fc], ANHARM)):
            n = coordinates[sector, i]
            diagonal += n * freq + alpha / 2 * n * (n - 1)
        static = np.diag(diagonal)
        bus = modes[2]
        for coupling, q in zip(COUPLING, modes[:2]):
            static += coupling * ((q + q.T) @ (bus + bus.T))[ix]
        drive = (bus.T @ bus + kappa / 2 * (bus @ bus + bus.T @ bus.T))[ix]
        energy, eigen = eigh(static)
        bare = [np.flatnonzero(sector == np.ravel_multi_index(label, dims))[0]
                for label in labels]
        targets = np.abs(eigen[bare]).argmax(axis=1)
        self.targets = eigen[:, targets]
        self.zero_drive_frequency = float(energy[targets[1]] - energy[targets[0]])
        # Midpoint product over a single period. Eigendecompositions can be
        # reused across all candidate frequencies: only the time scale changes.
        phase = 2 * np.pi * (np.arange(steps) + 0.5) / steps
        f_cycle = TABLE_FC * np.sqrt(abs(np.cos(np.pi *
                                      (BIAS + delta * np.cos(phase)))))
        self.energies, self.bases = np.linalg.eigh(
            static[None, :, :] + (f_cycle - fc)[:, None, None] * drive[None, :, :])

    def gap(self, frequency):
        phases = np.exp((-2j * np.pi / (self.steps * frequency)) * self.energies)
        unitaries = ((self.bases * phases[:, None, :]) @
                     self.bases.swapaxes(1, 2))
        product = np.eye(unitaries.shape[1], dtype=complex)
        for unitary in unitaries:
            product = unitary @ product
        multipliers, states = eig(product)
        overlap = np.sum(abs(self.targets.T @ states) ** 2, axis=0)
        doublet = np.argsort(overlap)[-2:]
        diff = float(abs(np.angle(multipliers[doublet[0]] /
                                  multipliers[doublet[1]])) / (2 * np.pi) * frequency)
        return diff, overlap[doublet]

    def resonance(self, half_width=0.04):
        grid = self.zero_drive_frequency + np.linspace(-half_width, half_width, 21)
        scan = [self.gap(freq)[0] for freq in grid]
        j = int(np.argmin(scan))
        if j in (0, len(grid)-1):
            raise ValueError("unbracketed gap")
        optimal = minimize_scalar(lambda f: self.gap(f)[0], bounds=(
            grid[j-1], grid[j+1]), method="bounded", options={"xatol": 5e-10})
        gap, overlap = self.gap(optimal.x)
        return {"pump_frequency_GHz": float(optimal.x),
                "population_oscillation_MHz": 1000 * gap,
                "two_static_state_overlap_of_each_Floquet_state": overlap.tolist()}


if __name__ == "__main__":
    results = {}
    with (threadpool_limits(limits=1) if threadpool_limits else nullcontext()):
        for gate, delta, measured in [
                ("iSWAP", 0.02801381, 1.079999), ("bSWAP", 0.07638280, 0.709999)]:
            results[gate] = {"delta_Phi0": delta,
                             "measured_oscillation_MHz_from_Fig4a": measured}
            checks = ([((3, 3, 4), 96), ((4, 4, 5), 128), ((4, 4, 7), 256)]
                      if gate == "iSWAP" else
                      [((3, 3, 4), 96), ((4, 4, 5), 128), ((4, 4, 7), 128),
                       ((4, 4, 9), 128), ((4, 4, 9), 256), ((5, 5, 9), 128)])
            for dims, steps in checks:
                label = "x".join(map(str, dims)) + "_" + str(steps)
                results[gate][label] = {}
                for kappa in [0, 1]:
                    sim = FloquetDoublet(gate, dims, delta, kappa, steps)
                    results[gate][label][str(kappa)] = sim.resonance(half_width=0.025)
    (ROOT / "roth_finite_drive.json").write_text(json.dumps(results, indent=2) + "\n")
