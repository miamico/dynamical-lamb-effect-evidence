"""Weak-drive dressed-response test for the Roth et al. (2017) coupler.

All Hamiltonians are in cyclic GHz (H/h). The ac perturbation is
df_c cos(2 pi f t) * [N_c + kappa (c^2 + c^dagger^2)/2].
The peak-to-peak population oscillation cycles at |df_c * W_ts| on
resonance. A leading-order formula is checked against independently
constructed three-mode Duffing Hamiltonians. Run with Python 3, NumPy,
and SciPy; the JSON is written next to this file.
"""

import json
from contextlib import nullcontext
from pathlib import Path

import numpy as np
from scipy.linalg import eigh

try:
    from threadpoolctl import threadpool_limits
except ImportError:
    threadpool_limits = None


ROOT = Path(__file__).resolve().parent
QUBIT_FREQ = np.array([4.420, 4.997])
COUPLING = np.array([0.116, 0.118])
ANHARM = np.array([-0.349, -0.330, -0.260])
BIAS = -0.108
TABLE_FC = 6.006


def perturbative(fc, ac, couplings, exchange_only=False):
    """Return signed exchange/pair response rows, number/squeeze columns."""
    delta = QUBIT_FREQ - fc
    sigma = QUBIT_FREQ + fc
    d1, d2 = 1 / delta
    s1, s2 = 1 / sigma
    gprod = np.prod(couplings)
    # Q|000> -> |002>; the two intermediate states are |101> and |011>.
    pair_squeeze = (d1 + d2) / (sum(delta) - ac)
    if exchange_only:
        return gprod * np.array([[d1 * d2, 0.0], [0.0, pair_squeeze]])
    # Couplings that create or annihilate two bare excitations also allow
    # the time ordering with |112> in the dressed ground state.
    pair_squeeze += (s1 + s2) / (sum(sigma) + ac)
    exchange_squeeze = (
        (d2 - s1) / (delta[1] - sigma[0] - ac)
        + (d1 - s2) / (delta[0] - sigma[1] - ac)
    )
    return gprod * np.array([
        [d1 * d2 + s1 * s2, exchange_squeeze],
        [-d1 * s2 - d2 * s1, pair_squeeze],
    ])


def mode_operator(dimensions, mode):
    factors = [np.eye(dimension) for dimension in dimensions]
    factors[mode] = np.diag(np.sqrt(np.arange(1, dimensions[mode])), k=1)
    return np.kron(np.kron(factors[0], factors[1]), factors[2])


def exact(fc, anharm, couplings, dimensions, exchange_only=False):
    modes = [mode_operator(dimensions, i) for i in range(3)]
    number = [mode.T @ mode for mode in modes]
    dimension = np.prod(dimensions)
    identity = np.eye(dimension)
    hamiltonian = np.zeros((dimension, dimension))
    for freq, alpha, n in zip([*QUBIT_FREQ, fc], anharm, number):
        hamiltonian += freq * n + alpha / 2 * n @ (n - identity)
    bus = modes[2]
    for coupling, mode in zip(couplings, modes[:2]):
        if exchange_only:
            hamiltonian += coupling * (mode.T @ bus + mode @ bus.T)
        else:
            hamiltonian += coupling * (mode.T + mode) @ (bus.T + bus)
    energies, eigvec = eigh(hamiltonian)
    states = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (1, 1, 0)]
    bare = np.ravel_multi_index(np.array(states).T, dimensions)
    selected = np.abs(eigvec[bare]).argmax(axis=1)
    assert len(set(selected)) == len(bare)
    phases = np.sign(eigvec[bare, selected])
    ground, qubit1, qubit2, both = (eigvec[:, selected] * phases).T
    targets = [(qubit1, qubit2), (ground, both)]
    operators = [number[2], (bus @ bus + bus.T @ bus.T) / 2]
    matrix = np.array([[final @ operator @ initial for operator in operators]
                       for initial, final in targets])
    return matrix, {
        "labeled_state_overlaps": (eigvec[bare, selected] ** 2).tolist(),
        "transition_frequencies_GHz": [
            float(energies[selected[2]] - energies[selected[1]]),
            float(energies[selected[3]] - energies[selected[0]]),
        ],
    }


def population_slopes(fc, matrix):
    # f_R/(delta/Phi0) in MHz from Roth Eq. (2).
    freq_slope = abs(np.pi / 2 * fc * np.tan(np.pi * BIAS))
    results = {}
    for kappa in [0, 1, -1]:
        signed = 1000 * freq_slope * (matrix[:, 0] + kappa * matrix[:, 1])
        results[str(kappa)] = {
            "signed_exchange_pair_MHz_per_Phi0": signed.tolist(),
            "exchange_over_pair_abs": (
                abs(float(signed[0] / signed[1])) if signed[1] else None
            ),
        }
    return results


def report(fc):
    approx = perturbative(fc, ANHARM[2], COUPLING)
    rwa = perturbative(fc, ANHARM[2], COUPLING, exchange_only=True)
    harmonic = perturbative(fc, 0, COUPLING)
    assert np.allclose(harmonic[:, 0], harmonic[::-1, 1], rtol=1e-12)
    cutoffs = [(2, 2, 2), (2, 2, 3), (3, 3, 3), (3, 3, 4),
               (4, 4, 5), (5, 5, 6)]
    convergence = {}
    for dims in cutoffs:
        matrix, state_info = exact(fc, ANHARM, COUPLING, dims)
        convergence["x".join(map(str, dims))] = {
            "matrix": matrix.tolist(), "population_slopes": population_slopes(fc, matrix),
            **state_info,
        }
    rwa_exact, _ = exact(fc, ANHARM, COUPLING, cutoffs[-1], exchange_only=True)
    # Verify all four signed perturbative elements by scaling the actual
    # couplings. An independent cutoff records whether the low manifold is stable.
    gscale = 0.02
    scaled, _ = exact(fc, ANHARM, gscale * COUPLING, (4, 4, 5))
    rel = np.abs(scaled / gscale ** 2 / approx - 1)
    assert rel.max() < 1e-4, rel
    assert np.allclose(convergence["4x4x5"]["matrix"],
                       convergence["5x5x6"]["matrix"], atol=2e-8)
    assert np.max(np.abs([rwa_exact[1, 0], rwa_exact[0, 1]])) < 1e-12
    full = np.array(convergence["5x5x6"]["matrix"])
    ratio_examples = {}
    for magnitude in (4.1537, 4.3856, 4.9):
        solutions = [(full[0, 0] - sign * magnitude * full[1, 0]) /
                     (sign * magnitude * full[1, 1] - full[0, 1])
                     for sign in (1, -1)]
        ratio_examples[str(magnitude)] = {
            "kappa_exact_full_static": solutions,
            "relative_pair_squeezing_amplitude": [
                kappa * full[1, 1] / full[1, 0] for kappa in solutions],
            "abs_kappa_exact_exchange_only_static": abs(
                rwa_exact[0, 0] / (magnitude * rwa_exact[1, 1])),
        }
    return {
        "f_c_at_bias_GHz": fc,
        "bare_two_bus_minus_pair_GHz": 2 * fc + ANHARM[2] - sum(QUBIT_FREQ),
        "frequency_slope_GHz_per_Phi0": abs(np.pi/2 * fc * np.tan(np.pi * BIAS)),
        "leading_response_over_g1g2_GHz^-2": (approx / np.prod(COUPLING)).tolist(),
        "leading_population_slopes": population_slopes(fc, approx),
        "exchange_only_static_leading_slopes": population_slopes(fc, rwa),
        "exchange_only_static_exact_matrix": rwa_exact.tolist(),
        "exchange_only_static_exact_slopes": population_slopes(fc, rwa_exact),
        "harmonic_bus_leading_response_over_g1g2_GHz^-2": (
            harmonic / np.prod(COUPLING)).tolist(),
        "exact_convergence": convergence,
        "weak_coupling_test_max_relative_error": float(rel.max()),
        "conditional_magnitude_ratio_examples": ratio_examples,
        "leading_kappa_solutions_if_ratio_4.9_and_equal_flux_scales": [
            float((approx[0, 0] - ratio * approx[1, 0]) /
                  (ratio * approx[1, 1] - approx[0, 1])) for ratio in (4.9, -4.9)
        ],
    }


if __name__ == "__main__":
    with (threadpool_limits(limits=1) if threadpool_limits else nullcontext()):
        results = {
            "source_doi": "10.1103/PhysRevA.96.062323",
            "inputs_GHz": {"qubit_frequencies": QUBIT_FREQ.tolist(),
                           "qubit_bus_couplings": COUPLING.tolist(),
                           "signed_anharmonicities_q1_q2_bus": ANHARM.tolist()},
            "bias_in_flux_quanta": BIAS,
            "matrix_convention": "rows iSWAP,bSWAP; columns N_c,Q=(c^2+c^dagger^2)/2",
            "table_entry_at_bias": report(TABLE_FC),
            "table_entry_at_zero_flux": report(
                TABLE_FC * np.sqrt(abs(np.cos(np.pi * BIAS)))),
        }
    (ROOT / "roth_squeezing.json").write_text(json.dumps(results, indent=2) + "\n")
