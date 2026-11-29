"""Test Lu et al.'s zero-bias coupling curvature using the published Fig. 2(b)."""
import argparse
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
CSV = ROOT / "lu_fig2b_exchange.csv"


def digitize(pdf):
    import fitz

    with fitz.open(pdf) as document:
        drawings = document[1].get_drawings()
    centers = []
    for drawing in drawings:
        color = drawing["fill"]
        rect = drawing["rect"]
        if not (color and .49 < color[1] < .52 and 1.8 < rect.width < 2.0):
            continue
        x, y = (rect.x0 + rect.x1)/2, (rect.y0 + rect.y1)/2
        if abs(x - 363.215) < .05 and abs(y - 184.76) < .05:
            continue  # Legend symbol.
        centers.append((x, y))
    if len(centers) != 22:
        raise ValueError("Unexpected Fig. 2(b) drawing. Use the lab-hosted published PDF.")
    x, y = np.array(sorted(centers)).T
    flux = .5*(x-350.577)/(526.094-350.577)
    # Right-axis tick marks at 0 and 300 MHz.
    exchange = 300*(236.965-y)/(236.965-148.748)
    np.savetxt(CSV, np.column_stack([flux, exchange]), delimiter=",",
               header="flux_over_flux_quantum,exchange_MHz", comments="")


def analyze():
    flux, exchange = np.loadtxt(CSV, delimiter=",", skiprows=1).T
    fits = {}
    for cutoff in [.15, .20, .25]:
        use = flux <= cutoff + .00001
        slope, intercept = np.polyfit(flux[use]**2, exchange[use], 1)
        residual = exchange[use] - (intercept+slope*flux[use]**2)
        # x=A cos(theta). The resonant complex Fourier coefficient of bx² is bA²/4.
        coeff = abs(slope)/4
        fits[f"{cutoff:.2f}"] = {
            "static_intercept_MHz": intercept, "static_x2_coefficient_MHz": slope,
            "direct_coefficient_MHz_per_A_squared": coeff,
            "points": int(use.sum()), "static_fit_rms_MHz": np.sqrt(np.mean(residual**2)),
            "peak_flux_over_phi0_for_0p5_MHz": np.sqrt(.5/coeff),
        }
    return fits


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--source-pdf", type=Path, help="published PRL PDF, Fig. 2(b)")
    args = parser.parse_args()
    if args.source_pdf:
        digitize(args.source_pdf)
    report = json.dumps(analyze(), indent=2)
    (ROOT / "flux_results.json").write_text(report + "\n")
    print(report)
