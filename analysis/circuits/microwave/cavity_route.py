"""A Duffing transmon and cavity with static exchange and two candidate pump operators.

Frequencies, energies/h and decay rates divided by 2π are all given in MHz.
"""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq, minimize_scalar
from threadpoolctl import threadpool_limits

ROOT = Path(__file__).resolve().parent
PRIOR = ROOT / "baseline"
if not PRIOR.is_dir():
    PRIOR = ROOT.parent / "dle-validation"
sys.path.insert(0, str(PRIOR))
from analyze import background, fit_model, get_data, split
from physics import FiniteProbe, commutator, dissipator


def excitation_block(count, fq, fr, exchange, alpha):
    """Static eigenenergies and eigenvectors, labeled by bare transmon branch."""
    atom = np.arange(count + 1)
    diagonal = atom*fq + (count-atom)*fr + alpha*atom*(atom-1)/2
    hops = exchange*np.sqrt((count-atom[:-1])*(atom[:-1]+1))
    if count == 0:
        return diagonal, np.ones((1, 1))
    energies, vectors = eigh_tridiagonal(diagonal, hops)
    energies, vectors = energies[::-1], vectors[:, ::-1].copy()
    vectors *= np.where(vectors.diagonal() < 0, -1, 1)
    return energies, vectors


def static_parameters(fq, fr, pull, alpha):
    # The one-excitation sector fixes both observed dressed frequencies.
    def bare_frequencies(exchange):
        difference = np.sqrt((fr-fq)**2 - 4*exchange**2)
        return (fq+fr-difference)/2, (fq+fr+difference)/2

    def pull_error(exchange):
        energies, _ = excitation_block(2, *bare_frequencies(exchange), exchange, alpha)
        return energies[1] - (fq+fr-pull)

    exchange = brentq(pull_error, 0, min(300, .4999*(fr-fq)))
    return (*bare_frequencies(exchange), exchange)


def pair_element(initial, final, route):
    """Bare pump raising part between exact static states that differ by two quanta."""
    transmon_n = np.arange(len(initial))
    cavity_n = len(initial)-1-transmon_n
    if route == "cavity":
        return final[transmon_n] @ (initial*np.sqrt((cavity_n+1)*(cavity_n+2)))
    return final[transmon_n+1] @ (initial*np.sqrt((cavity_n+1)*(transmon_n+1)))


def multilevel_gap(fcenter, static, alpha, route, coefficient, size=8):
    """Cross-check using the even sectors in the common half-pump rotating frame.

    Includes virtual transitions discarded by the resonant projection in the map.
    The pump rotating-wave approximation is still made.
    """
    counts = list(range(0, size+1, 2))
    blocks = [excitation_block(k, *static, alpha) for k in counts]
    offsets = np.cumsum([0] + [k+1 for k in counts])
    number = np.repeat(counts, [k+1 for k in counts])
    energies = np.concatenate([block[0] for block in blocks])
    pump = np.zeros((len(number), len(number)))
    for i, k in enumerate(counts[:-1]):
        sources, targets = blocks[i][1], blocks[i+1][1]
        for a in range(k+1):
            for b in range(k+3):
                element = coefficient*pair_element(sources[:, a], targets[:, b], route)
                row, col = offsets[i+1]+b, offsets[i]+a
                pump[row, col] = pump[col, row] = element

    def gap(offset):
        eigenvalues, eigenvectors = np.linalg.eigh(np.diag(energies-number*(fcenter+offset)) + pump)
        # |g0> and the dressed branch adiabatically connected to |e1>.
        weights = eigenvectors[0]**2 + eigenvectors[2]**2
        indices = np.argsort(weights)[-2:]
        return abs(np.diff(eigenvalues[indices])[0])

    optimum = minimize_scalar(gap, bounds=(-1., 1.), method="bounded",
                              options={"xatol": 1e-11})
    return {"shift_in_half_pump_MHz": float(optimum.x), "minimum_gap_MHz": float(optimum.fun)}


def make_model(levels, parameters, route, alpha=-188.):
    fcenter, fr, pull, strength = parameters[:4]
    fq = 2*fcenter-fr+pull
    static = static_parameters(fq, fr, pull, alpha)
    blocks = [excitation_block(k, *static, alpha) for k in range(levels+3)]
    energies = np.zeros((2, levels))
    cavity = np.zeros((2*levels, 2*levels))
    transmon = np.zeros_like(cavity)
    pair = np.zeros_like(cavity)
    for q in range(2):
        for n in range(levels):
            k = q+n
            index = q*levels+n
            energies[q, n] = blocks[k][0][q]
            source = blocks[k][1][:, q]
            j = np.arange(k+1)
            if n+1 < levels:
                target = blocks[k+1][1][:, q]
                cavity[index, index+1] = target[j] @ (source*np.sqrt(k-j+1))
            if q == 0:
                target = blocks[k+1][1][:, 1]
                transmon[n, n+levels] = target[j+1] @ (source*np.sqrt(j+1))
                if n+1 < levels:
                    pair[levels+n+1, n] = pair_element(source, blocks[k+2][1][:, 1], route)

    ground_element = pair[levels+1, 0]
    pair /= ground_element
    cavity /= cavity[0, 1]
    transmon /= transmon[0, levels]
    photons = np.arange(levels)[None, :]
    atoms = np.arange(2)[:, None]
    nonlinear_energy = energies - (photons*fr + atoms*(fq-photons*pull))

    model = FiniteProbe(levels)
    extra = commutator(np.diag(nonlinear_energy.ravel()))
    extra[0] = 0  # Row 0 enforces the density-matrix trace.
    model.norm += extra
    replacements = {3: commutator(pair+pair.T), 4: commutator(cavity+cavity.T),
                    5: dissipator(cavity), 6: dissipator(transmon)}
    for index, matrix in replacements.items():
        matrix[0] = 0
        model.parts[index] = matrix
    model.trace_a = cavity.T.ravel(order="F")
    ladder = [pair[levels+n+1, n]/np.sqrt(n+1) for n in range(levels-1)]
    coefficient = strength/ground_element
    details = {
        "bare_q_MHz": static[0], "bare_r_MHz": static[1], "exchange_MHz": static[2],
        "alpha_MHz": alpha, "pump_operator_coefficient_MHz": coefficient,
        "matrix_ground": ground_element, "ladder_relative": ladder,
        "nonlinear_levels_MHz": nonlinear_energy.tolist(),
        "multilevel_gap_check": multilevel_gap(fcenter, static, alpha, route, coefficient),
    }
    return model, details


def evaluate(model, parameters, x, y, data, training, held):
    amplitude = np.abs(model.amplitude(x, y, *parameters))
    nuisance = background(x, y).reshape(len(x), len(y), 3)
    design = np.concatenate((amplitude[:, :, None], nuisance), axis=2)
    linear = np.linalg.lstsq(design[training].reshape(-1, 4), data[training].ravel(), rcond=None)[0]
    prediction = design @ linear
    return {
        "train_rms": rms(prediction[training]-data[training]),
        "held_rms": rms(prediction[held]-data[held]),
        "linear_background_and_gain": linear.tolist(),
    }, prediction


def rms(values):
    return float(np.sqrt(np.mean(values**2)))


def run():
    baseline = json.loads((PRIOR / "results/results.json").read_text())["fits"]["finite_blue"]
    common = np.array(list(baseline["parameters"].values()))
    x, y, data = get_data()
    training, held = split(x)
    results, maps = {}, {}
    for route in ("baseline", "direct", "cavity"):
        if route == "baseline":
            model, details = FiniteProbe(6), {}
        else:
            model, details = make_model(6, common, route)
        scores, maps[route] = evaluate(model, common, x, y, data, training, held)
        results[route] = {**details, **scores}
        print(route, scores["held_rms"], flush=True)
        if route == "baseline":
            continue

        # Update the full finite-probe fit on training columns only. Rediagonalize
        # the static Hamiltonian at the optimum and repeat to check self-consistency.
        parameters = common.copy()
        fits = []
        for _ in range(2):
            fitted, _ = fit_model("finite_blue", x, y, data, training, held, model, start=parameters)
            fits.append(fitted)
            parameters = np.array(list(fitted["parameters"].values()))
            model, details = make_model(6, parameters, route)
        score, spectrum = evaluate(model, parameters, x, y, data, training, held)
        result = {"fits": fits, "consistent_rediagonalization": score, "static_subspace_details": details}
        maps[route+"_refit"] = spectrum
        results[route+"_refit"] = result
        if route == "cavity":
            for cutoff in (5, 7):
                check, _ = make_model(cutoff, parameters, route)
                _, small = evaluate(check, parameters, x[::3], y[::2], data[::3, ::2],
                                    training[::3], held[::3])
                result[f"cutoff_{cutoff}_subgrid_diff_rms"] = rms(spectrum[::3, ::2]-small)
        print(route, "refit", score["held_rms"], flush=True)

    results["comparison"] = {
        "map_shape": list(data.shape), "held_pixel_count": int(held.sum())*len(y),
        "common_parameters_map_difference_rms": rms(maps["direct"]-maps["cavity"]),
        "refitted_held_difference_rms": rms((maps["direct_refit"]-maps["cavity_refit"])[held]),
    }
    (ROOT / "cavity_route_results.json").write_text(json.dumps(results, indent=2) + "\n")
    np.savez_compressed(ROOT / "cavity_route_maps.npz", x=x, y=y, data=data, held=held, **maps)


if __name__ == "__main__":
    with threadpool_limits(1):
        run()
