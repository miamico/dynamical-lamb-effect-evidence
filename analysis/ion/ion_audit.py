"""Read Cheng et al. Fig. 2 error-bar centers and test the excitation-number null.

The CSV supplied alongside this file is sufficient for the numerical analysis.
To redigitize from arXiv:2510.23050v1, supply its PDF with --source-pdf.
"""
import argparse
import csv
import io
import json
from pathlib import Path

import numpy as np
from scipy.ndimage import find_objects, label
from scipy.optimize import least_squares
from scipy.special import j1

ROOT = Path(__file__).resolve().parent
CSV = ROOT / "inputs" / "cheng_figure2.csv"
# Pixel centers of labeled axes in the original 3950 x 2800 arXiv artwork.
X_ZERO, X_TWO_MS = 365.5, 3508.5
SPIN_MINUS_ONE, SPIN_PLUS_ONE = 2326.0, 541.5
PHONON_ZERO, PHONON_ONE = 2329.5, 608.5
COLORS = {"pe_on": (42, 156, 140), "n_on": (230, 110, 80),
          "n_off": (232, 195, 107)}


def cap_edges(image, color, position, inward):
    """Find exact flat color terminations at a cap end, allowing two px in x."""
    visible = np.zeros(image.shape[0], dtype=bool)
    for x in range(position - 2, position + 3):
        edge = np.all(image[:, x] == color, axis=1)
        inner = np.all(image[:, x + 6 * inward] == color, axis=1)
        outer = np.any(image[:, x - inward] != color, axis=1)
        visible |= edge & inner & outer
    return visible


def cap_centers(image, color, left, right):
    # Both ends of each horizontal bar must be visible on the same five rows.
    # Capping requires matching x endpoints; smooth theory lines do not qualify.
    visible = cap_edges(image, color, left, 1) & cap_edges(image, color, right, -1)
    visible[:368] = False
    visible[2405:] = False
    components = find_objects(label(visible)[0])
    strips = [s[0] for s in components if s[0].stop - s[0].start >= 5]
    if len(strips) == 2:
        return [(s.start + s.stop - 1) / 2 for s in strips]
    return None


def digitize(pdf):
    import fitz
    from PIL import Image

    with fitz.open(pdf) as doc:
        images = doc[3].get_images()
        ref = next(item[0] for item in images if item[2:4] == (3950, 2800))
        image = np.asarray(Image.open(io.BytesIO(doc.extract_image(ref)["image"])).convert("RGB"))
    rows = []
    # Endpoints of the time series overlap with the frame, so use interior points.
    for index in range(1, 29):
        left = round(339.7 + 108.12 * index)
        right = left + 67
        x = (left + right) / 2
        t = 2 * (x - X_ZERO) / (X_TWO_MS - X_ZERO)
        for name, color in COLORS.items():
            ends = cap_centers(image, color, left, right)
            if ends is None:
                continue
            zero, one = ((SPIN_MINUS_ONE, SPIN_PLUS_ONE) if name == "pe_on"
                         else (PHONON_ZERO, PHONON_ONE))
            center = np.mean(ends)
            rows.append((index, t, name, (zero-center)/(zero-one),
                         (ends[1]-ends[0])/(2*(zero-one)), x, *ends))
    with CSV.open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(("marker_index", "t_ms", "series", "value", "halfbar",
                         "x_pixel", "top_cap_y_pixel", "bottom_cap_y_pixel"))
        writer.writerows(rows)


def frequency(t, y, weights=None, free_phase=True):
    """Descriptive fit to the digitized oscillator samples. Frequency is in kHz."""
    def residual(p):
        offset, amplitude, damping, f = p[:4]
        phase = p[4] if free_phase else 0.
        prediction = offset - amplitude*np.exp(-damping*t)*np.cos(2*np.pi*f*t + phase)
        error = prediction - y
        return error if weights is None else error / weights
    guess = [.55, .5, .4, 2.]
    low, high = [0, 0, 0, 1], [1.5, 1.5, 4, 3]
    if free_phase:
        guess.append(0)
        low.append(-np.pi/2)
        high.append(np.pi/2)
    fit = least_squares(residual, guess, bounds=(low, high))
    return float(fit.x[3])


def analyze():
    with CSV.open() as stream:
        rows = list(csv.DictReader(stream))
    selected = [row for row in rows if row["series"] == "n_on"]
    t, values, bars = (np.array([float(row[col]) for row in selected])
                        for col in ("t_ms", "value", "halfbar"))
    # g0/2pi is specified by the experimental paper. For P=sin²(Gt), the
    # ordinary population oscillation frequency is twice G/2pi.
    g_khz = 1.92 * j1(1.5)
    predicted = 2 * g_khz
    peak = json.loads((ROOT/"inputs"/"fig2_peak_check.json").read_text())
    early = {key: {"value": peak[src]["value"], "plotted_halfbar": peak[src]["halfbar"]}
             for key, src in (("pe_on","Pe"), ("n_on","n_on"), ("n_off","n_off"))}
    t_early = peak["t_ms"]
    f = frequency(t, values)
    return {
        "predicted_G_over_2pi_kHz": g_khz,
        "predicted_population_frequency_kHz": predicted,
        "predicted_first_max_ms": 1/(2*predicted),
        "data_scope": "Earlier 21-marker subset for the frequency-selection check. For the complete trace see ion_rate_uncertainty.json.",
        "points_in_phonon_frequency_fit": len(t),
        "descriptive_phonon_frequency_kHz_unweighted": f,
        "descriptive_phonon_frequency_kHz_fixed_phase": frequency(t, values, free_phase=False),
        "descriptive_phonon_frequency_kHz_weighted": frequency(t, values, weights=bars),
        "fractional_offset_from_ideal": f/predicted - 1,
        "early_point_t_ms": t_early, "early_point_data": early,
        "exchange_plus_calibrated_heating_upper_bound_on_delta_Pe": .05 + 20*t_early/1000,
        "notes": "Halfbars are read from the plotted error bars. No shot counts, probability of a mechanism, or statistical error on calibration are inferred."
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--source-pdf", type=Path, help="arXiv:2510.23050v1 PDF")
    args = parser.parse_args()
    if args.source_pdf:
        digitize(args.source_pdf)
    report = json.dumps(analyze(), indent=2)
    (ROOT / "inputs" / "ion_results.json").write_text(report + "\n")
    print(report)
