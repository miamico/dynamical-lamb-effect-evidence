"""Read the solid (imperfection-inclusive) curves in Cheng Fig. 3(d).

Usage: python fig3d_model_check.py cheng_arxiv_2510.23050v1.pdf
The marker stem covers the red solid curve near the 0.303-ms checkpoint.
Interpolate the curve on unobstructed columns on both sides. A second estimate
and a conservative graphical reading range use the visible line edges.
"""
import argparse
import json
from pathlib import Path

import fitz
import numpy as np
from scipy.ndimage import find_objects, label

from cheng_joint import embedded_image


GOLD = (232, 195, 107)
RED = (230, 110, 80)
X_CHECK = 3265.5


def stripe(image, color, x, low, high):
    """Return lower and upper ordinate of the one visible stripe in a local band."""
    colored = np.all(image[1460:2660, x] == color, axis=1)
    candidates = []
    for span in find_objects(label(colored)[0]):
        if span[0].stop - span[0].start < 4:
            continue
        top_row = 1460 + span[0].start
        bottom_row = 1460 + span[0].stop - 1
        lower, upper = (2665-bottom_row)/1161, (2665-top_row)/1161
        if low < (lower + upper)/2 < high:
            candidates.append((lower, upper))
    if len(candidates) != 1:
        raise ValueError(f'Unresolved curve at column {x}.')
    return candidates[0]


def interpolate(image, color, low, high):
    # The error bars stop before these strips, and the separate dot-dashed
    # curve lies outside the chosen ordinate interval.
    columns = np.r_[3211:3231, 3300:3320]
    points = [np.mean(stripe(image, color, x, low, high)) for x in columns]
    return {str(degree): float(np.polyfit(columns - X_CHECK, points, degree)[-1])
            for degree in (1, 2, 3)}


def assess(path):
    with fitz.open(path) as doc:
        image = embedded_image(doc, 4, (4167, 3000))
    plus = interpolate(image, GOLD, 0.60, 0.728)
    minus = interpolate(image, RED, 0.022, 0.072)
    # Gold is visible at the checkpoint itself. Red rises through the region
    # masked by the red marker; read the closest unobscured columns on each
    # side with sufficient gap from its horizontal cap. Bracketing the full
    # line thickness allows for any monotone shape between those columns.
    gold_pixels = [stripe(image, GOLD, x, 0.680, 0.696) for x in (3265, 3266)]
    left_red, right_red = [stripe(image, RED, x, 0.035, 0.059) for x in (3231, 3300)]
    central_gold = float(np.mean(gold_pixels))
    central_red = float(np.interp(X_CHECK, [3231,3300],
                                  [np.mean(left_red),np.mean(right_red)]))
    bracket = [float(np.min(gold_pixels) - right_red[1]),
               float(np.max(gold_pixels) - left_red[0])]
    return {'figure': 'Cheng arXiv v1, Fig. 3(d), solid curves with imperfections',
            'time_ms': (X_CHECK - 2472.5)/2620,
            'plus_by_interpolation_degree': plus,
            'minus_by_interpolation_degree': minus,
            'projected_difference_by_interpolation_degree': {k: plus[k] - minus[k] for k in plus},
            'direct_gold_center_ordinate': central_gold,
            'red_interpolated_from_two_nearest_uncovered_columns': central_red,
            'independent_local_difference': central_gold - central_red,
            'conservative_line_marker_reading_bracket': bracket,
            'bracket_assumption': 'The red solid curve increases through the central marker as it does on either side. Includes full printed line thickness; not an experimental confidence interval.'}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source_pdf', type=Path)
    args = parser.parse_args()
    print(json.dumps(assess(args.source_pdf), indent=2))
