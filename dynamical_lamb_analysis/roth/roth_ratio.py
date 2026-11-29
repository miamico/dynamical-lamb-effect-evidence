"""Reanalyse Fig. 4 of Roth et al., Phys. Rev. A 96, 062323 (2017).

By default read the accompanying digitization. To repeat it with PyMuPDF,
run this file with --source-pdf /path/to/the/original-CHORUS-accepted.pdf .
Page and path indices refer to the publisher's accepted file with cover sheet.
"""

import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parent
CSV = ROOT / "roth_fig4_triangles.csv"
PUBLISHER = "https://link.aps.org/accepted/10.1103/PhysRevA.96.062323"
ARCHIVE = "https://web.archive.org/web/20240904042435id_/" + PUBLISHER
SHA256 = "457d7221beb7a24214e29fb216f08dd6cb6ed93b7c8e51197ecb0927671f9da3"


def extract(source):
    import fitz

    if hashlib.sha256(source.read_bytes()).hexdigest() != SHA256:
        raise ValueError("The vector path indices refer to the complete archived CHORUS PDF.")
    document = fitz.open(source)
    drawings = document[6].get_drawings()

    def xcoord(x):
        start = drawings[2]["rect"].x0
        stop = drawings[6]["rect"].x0
        return 0.20 * (x - start) / (stop - start)

    def ycoord(y):
        start = drawings[7]["rect"].y0
        stop = drawings[11]["rect"].y0
        return 8 * (y - start) / (stop - start)

    with CSV.open("w", newline="") as stream:
        out = csv.writer(stream)
        out.writerow(["branch", "delta_over_phi0", "oscillation_frequency_MHz", "vector_path_index"])
        for name, indices in [("iSWAP", range(48, 54)), ("bSWAP", range(22, 27))]:
            for index in indices:
                draw = drawings[index]
                assert len(draw["items"]) == 3 and all(s[0] == "l" for s in draw["items"])
                assert draw["fill"] == draw["color"]
                box = draw["rect"]
                delta = xcoord(0.5 * (box.x0 + box.x1))
                freq = ycoord(0.5 * (box.y0 + box.y1))
                out.writerow([name, f"{delta:.8f}", f"{freq:.6f}", index])


def theory():
    q1, q2, g1, g2 = 4.420, 4.997, 0.116, 0.118    # GHz
    theta = -0.108                                  # units of Phi_0
    fc0 = 6.006                                     # zero-flux frequency, GHz
    fc = fc0 * np.sqrt(np.cos(np.pi * theta))
    slope = abs(fc * np.pi * np.tan(np.pi * theta) / 2.0)
    d1m, d2m = q1 - fc, q2 - fc
    d1p, d2p = q1 + fc, q2 + fc
    exchange = 1 / (d1m * d2m) + 1 / (d1p * d2p)
    pair = 1 / (d1m * d2p) + 1 / (d1p * d2m)
    adiabatic = 0.5 * sum(d**-2 for d in (d1m, d2m, d1p, d2p))
    # Eq. (15)/(17) gives a Pauli-product coefficient (factor 1/4).
    # The matrix element is 2 Omega, and population cycles at 4|Omega|/(2*pi).
    # The product below therefore gives slopes in MHz per unit delta/Phi0.
    common = 1e3 * g1 * g2 * slope
    return {
        "f1_f2_g1_g2_GHz": [q1, q2, g1, g2],
        "coupler_zero_flux_GHz": fc0,
        "bias_flux_over_phi0": theta,
        "coupler_at_bias_GHz": fc,
        "transfer_slope_GHz_per_flux_quantum": slope,
        "A_and_absB_per_GHz_squared": [exchange, abs(pair)],
        "ratio": abs(exchange / pair),
        "ratio_if_unbiased_6p006_used": abs((fc0**2 + q1*q2) / (fc0**2 - q1*q2)),
        "slopes_MHz_per_flux_quantum": {
            "iSWAP": common * abs(exchange), "bSWAP": common * abs(pair),
            "adiabatic_common": common * adiabatic,
        },
    }


def rates():
    with CSV.open() as stream:
        rows = list(csv.DictReader(stream))
    return {name: np.array([(float(r["delta_over_phi0"]), float(r["oscillation_frequency_MHz"]))
                            for r in rows if r["branch"] == name]) for name in ["iSWAP", "bSWAP"]}


def origin_slope(r):
    x, y = r.T
    return (x @ y) / (x @ x)


def slope_summary(curves, count):
    data = {name: arr[:count] for name, arr in curves.items()}
    slopes = {name: origin_slope(r) for name, r in data.items()}
    return {
        "counts": {name: len(r) for name, r in data.items()},
        "through_origin_MHz_per_flux_quantum": slopes,
        "i_to_b_ratio": slopes["iSWAP"] / slopes["bSWAP"],
    }


def results(curves, prediction):
    i, b = curves["iSWAP"], curves["bSWAP"]
    overlap = [max(i[0, 0], b[0, 0]), min(i[-1, 0], b[-1, 0])]
    interp = []
    for x in [overlap[0], 0.080, overlap[1]]:
        fi, fb = (np.interp(x, *r.T) for r in (i, b))
        interp.append({"delta_over_phi0": x, "i_MHz": fi, "b_MHz": fb, "ratio": fi / fb})
    all_points = slope_summary(curves, None)
    first_three = slope_summary(curves, 3)
    low_free = {name: np.polyfit(*arr[:3].T, deg=1).tolist() for name, arr in curves.items()}

    def shared_amplitude(ratio, n):
        # One free scale for both branches. This is a scale-insensitive check
        # separate from the figure, whose theoretical curves have no fit scale.
        x = np.r_[i[:n, 0], b[:n, 0] / ratio]
        y = np.r_[i[:n, 1], b[:n, 1]]
        a = (x @ y) / (x @ x)
        res = y - a * x
        return {"i_slope_MHz_per_flux_quantum": a,
                "b_slope_MHz_per_flux_quantum": a / ratio,
                "unweighted_RMS_MHz": np.sqrt(np.mean(res**2))}

    return {
        "source": {"accepted_manuscript": PUBLISHER, "archived_PDF": ARCHIVE, "sha256": SHA256,
                   "figure": "4(a), p. 6 of article; seventh PDF page, including cover",
                   "markers": "Only the six red and five blue experimental triangles; no error bars."},
        "theory": prediction, "lowest_2_each": slope_summary(curves, 2),
        "lowest_3_each": first_three, "lowest_4_each": slope_summary(curves, 4),
        "all_points": all_points,
        "first3_vs_prediction_percent": 100*(first_three["i_to_b_ratio"]/prediction["ratio"] - 1),
        "all_vs_prediction_percent": 100*(all_points["i_to_b_ratio"]/prediction["ratio"] - 1),
        "first3_free_intercept_as_sensitivity": {
            "slope_intercept_by_branch": low_free, "slope_ratio": low_free["iSWAP"][0]/low_free["bSWAP"][0]},
        "common_flux_range": overlap, "finite_amplitude_piecewise_linear_interpolation": interp,
        "common_amplitude_least_squares_sensitivity": {
            str(lab): {
                "adiabatic_equal_slopes": shared_amplitude(1., n),
                "nonadiabatic_ratio": shared_amplitude(prediction["ratio"], n),
            } for lab, n in [("lowest_3_each", 3), ("all", None)]},
        "figure2_rounded_example": {
            "delta_i": 0.063, "delta_b": 0.14, "rate_i_MHz": 2.8, "rate_b_MHz": 1.3,
            "normalized_ratio": (2.8/.063)/(1.3/.14)},
        "calibration": "Roth used dispersive shifts of gate modulation frequencies and a model to infer the flux amplitudes. Branch-specific scale uncertainties and correlations are not reported.",
        "uncertainties": "Vector plotting coordinates are deterministic. The paper gives no individual measurement error bars in Fig. 4(a). The finite-window ratios are descriptive, not tests with a reported confidence level.",
    }


def figure(curves, prediction):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MultipleLocator

    blue, red, grey = "#126080", "#A33F2B", "#313639"
    theory_slopes = prediction["slopes_MHz_per_flux_quantum"]
    with plt.rc_context({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False,
                         "savefig.dpi": 260, "pdf.fonttype": 42}):
        fig, ax = plt.subplots(figsize=(3.45, 2.56))
        x = np.linspace(0.0, 0.201)
        ax.plot(x, x*theory_slopes["adiabatic_common"], color=grey, lw=1.2, ls=":",
                label="Adiabatic (both)")
        for name, marker, color in [("iSWAP", "^", red), ("bSWAP", "v", blue)]:
            arr = curves[name]
            ax.plot(x, x*theory_slopes[name], color=color, lw=1.2,
                    ls="-" if name=="iSWAP" else "--", label=f"{name} theory")
            ax.scatter(*arr.T, marker=marker, s=28, color=color, edgecolor="white",
                       linewidth=0.4, label=f"{name} data", zorder=5)
        ax.set(xlabel=r"Flux modulation amplitude $\delta/\Phi_0$",
               ylabel="Oscillation frequency (MHz)", xlim=(-0.003, 0.203), ylim=(-0.08, 5.20))
        ax.yaxis.set_major_locator(MultipleLocator(1))
        ax.xaxis.set_major_locator(MultipleLocator(0.05))
        ax.tick_params(length=3)
        handles, labels = ax.get_legend_handles_labels()
        ordering = [2, 1, 4, 3, 0]
        fig.legend([handles[n] for n in ordering], [labels[n] for n in ordering], ncol=3,
                   loc="upper center", bbox_to_anchor=(0.515, 1.01), frameon=False,
                   fontsize=7, handlelength=1.65, handletextpad=0.35, columnspacing=1.1,
                   borderaxespad=0.3, labelspacing=0.27)
        fig.subplots_adjust(left=0.155, right=0.956, top=0.815, bottom=0.175)
        for suffix in ("pdf", "png"):
            fig.savefig(ROOT / f"roth_rates.{suffix}")
        plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-pdf", type=Path)
    args = parser.parse_args()
    if args.source_pdf is not None:
        extract(args.source_pdf)
    curves, prediction = rates(), theory()
    report = results(curves, prediction)
    (ROOT / "roth_ratio_results.json").write_text(json.dumps(report, indent=2) + "\n")
    figure(curves, prediction)


if __name__ == "__main__":
    main()
