"""Recover all 30 pump-on phonon markers in Cheng et al., arXiv:2510.23050v1, Fig. 2.

The input can be the arXiv PDF or its original 3950 x 2800 Fig. 2 RGB image.
Detect the pentagon from an independent legend template. Locate its two
horizontal error bars independently, including partially hidden caps with one
visible, fully inked 17- or 18-pixel stop. Report cap means and half-widths
in the units of the labeled axes. No theoretical trajectory is used.
"""
from argparse import ArgumentParser
from csv import DictReader, DictWriter
from io import BytesIO
import json
from pathlib import Path

import numpy as np
from PIL import Image
from scipy.ndimage import find_objects, label, maximum_filter1d

PUMP_COLOR = (230, 110, 80)
X_TICKS = (365.5, 1936.5, 3508.5)
Y_TICKS = (2329.5, 1469.0, 608.5)
# Black frame and captions may hide the outermost caps, never the inward flank.
FIRST_PLOT_X, LAST_PLOT_X = 373, 3508
FIRST_DATA_Y, LAST_DATA_Y = 368, 2404
LEGEND_X, LEGEND_Y = 2138, 307


def read_artwork(path):
    if path.suffix.lower() == '.pdf':
        import fitz
        with fitz.open(path) as doc:
            entries = [x for x in doc[3].get_images() if x[2:4] == (3950, 2800)]
            if len(entries) != 1:
                raise ValueError('Expected the original Figure 2 artwork on arXiv PDF page 4.')
            payload = doc.extract_image(entries[0][0])['image']
        image = Image.open(BytesIO(payload))
    else:
        image = Image.open(path)
    if image.size != (3950, 2800):
        raise ValueError('Input must be the native 3950 x 2800 arXiv Figure 2 artwork.')
    return np.asarray(image.convert('RGB'))


def intervals(mask):
    return [(s[0].start, s[0].stop - 1) for s in find_objects(label(mask)[0])]


def shape_center(red, left, right, upper_edges, lower_edges):
    # The pentagon shoulders are outside its broad vertical error-bar stem.
    offsets = np.r_[np.arange(-25, -9), np.arange(10, 26)]
    legend_rows = np.arange(-32, 33)
    mark = red[LEGEND_Y+legend_rows[:, None], LEGEND_X+offsets]
    top = legend_rows[np.argmax(mark, axis=0)]
    bottom = legend_rows[len(legend_rows)-1-np.argmax(mark[::-1], axis=0)]
    # One-pixel horizontal raster phase can change the rounded shoulder edge.
    center_x = (left + right) / 2
    trial_rows = np.arange(400, 2389)
    scores = []
    for x in (int(np.floor(center_x)), int(np.ceil(center_x))):
        visible = (x+offsets >= FIRST_PLOT_X) & (x+offsets <= LAST_PLOT_X)
        xp = x + offsets[visible]
        up = upper_edges[trial_rows[:, None]+top[visible], xp]
        down = lower_edges[trial_rows[:, None]+bottom[visible], xp]
        scores.append((up.mean(axis=1)+down.mean(axis=1))/2)
    scores = np.maximum.reduce(scores)
    best = np.flatnonzero(scores == scores.max())
    y = float(np.mean(trial_rows[best]))
    rival = scores[abs(trial_rows-y) > 12].max()
    if np.ptp(trial_rows[best]) > 3 or scores.max()-rival < 0.10:
        raise ValueError(f'Unresolved shoulder match near x={center_x:.1f}.')
    return y, float(scores.max()), float(rival)


def cap_end_rows(red, edge_x, inward):
    rows = np.zeros(red.shape[0], dtype=bool)
    if FIRST_PLOT_X < edge_x < LAST_PLOT_X:
        for x in range(edge_x-2, edge_x+3):
            rows |= red[:, x] & red[:, x+6*inward] & ~red[:, x-inward]
    rows[:FIRST_DATA_Y] = False
    rows[LAST_DATA_Y+1:] = False
    return rows


def cap_pair(red, left, right, shape_y):
    ends = [cap_end_rows(red, left, 1), cap_end_rows(red, right, -1)]
    xmin = max(FIRST_PLOT_X, left+3)
    xmax = min(LAST_PLOT_X, right-3)
    candidates = []
    # A cap can also be validated by coincident horizontal stops at BOTH ends,
    # even where another color covers its middle (e.g. indices 7 and 14).
    for lo, hi in intervals(ends[0] & ends[1]):
        count = 1+hi-lo
        if count >= 5:
            candidates.append(((lo+hi)/2, 4 if 17 <= count <= 18 else 2))
    for rows in ends:
        for lo, hi in intervals(rows):
            count = 1+hi-lo
            if 17 <= count <= 18 and red[lo:hi+1, xmin:xmax+1].mean() >= .97:
                candidates.append(((lo+hi)/2, 3))
    # A marker shoulder is <26 px from its center. The two independent cap
    # centers must both be visible and bracket the independently located shape.
    upper = [(y, q) for y, q in candidates if y < shape_y-26]
    lower = [(y, q) for y, q in candidates if y > shape_y+26]
    pairs = [(min(q1, q2), q1+q2, -abs((a+b)/2-shape_y), a, b)
             for a, q1 in upper for b, q2 in lower if abs((a+b)/2-shape_y) <= 2.5]
    if not pairs:
        raise ValueError(f'No two observed caps flank the pentagon near y={shape_y}.')
    winners = [pair for pair in pairs if pair[:2] == max(pairs)[:2]]
    if max(p[3] for p in winners)-min(p[3] for p in winners) > 4:
        raise ValueError('Multiple distinct cap pairs fit the geometry.')
    return max(pairs)[-2:]


def digitize(path):
    artwork = read_artwork(path)
    red = (artwork == PUMP_COLOR).all(axis=2)
    upper = maximum_filter1d(red & ~np.roll(red, 1, axis=0), 3, axis=0)
    lower = maximum_filter1d(red & ~np.roll(red, -1, axis=0), 3, axis=0)
    records = []
    for index in range(30):
        # Cap width 68 pixels; cap centers repeat every 108.12 px.
        left = round(339.7 + 108.12 * index)
        right = left + 67
        x = (left+right)/2
        y, local, rival = shape_center(red, left, right, upper, lower)
        a, b = cap_pair(red, left, right, y)
        center = (a+b)/2
        records.append({
            'marker_index':index, 't_ms':2*(x-X_TICKS[0])/(X_TICKS[2]-X_TICKS[0]),
            'value':(Y_TICKS[0]-center)/(Y_TICKS[0]-Y_TICKS[2]),
            'halfbar':(b-a)/(2*(Y_TICKS[0]-Y_TICKS[2])), 'x_pixel':x,
            'y_pixel':center, 'shape_y_pixel':y, 'top_cap_y_pixel':a,
            'bottom_cap_y_pixel':b, 'local_score':local, 'alternate_score':rival
        })
    return records


def peak_readout(path, peak):
    """At the early high-spin sample the entire right stop of each cap is visible."""
    image = read_artwork(path)
    right = int(peak['x_pixel'] + 33.5)
    result = {'marker_index': peak['marker_index'], 't_ms': peak['t_ms']}
    for key, color, zero, one in [('Pe', (42, 156, 140), 2326.0, 541.5),
                                   ('n_off', (232, 195, 107), Y_TICKS[0], Y_TICKS[2])]:
        ink = (image == color).all(axis=2)
        strips = [(lo+hi)/2 for lo, hi in intervals(cap_end_rows(ink, right, -1))
                  if 17 <= hi-lo+1 <= 18]
        if len(strips) != 2:
            raise ValueError(f'Expected two unobstructed right cap stops for {key}.')
        top, bottom = strips
        result[key] = {'value': (zero-(top+bottom)/2)/(zero-one),
                       'halfbar': (bottom-top)/(2*(zero-one)),
                       'top_cap_y_pixel': top, 'bottom_cap_y_pixel': bottom}
    result['n_on'] = {k: peak[k] for k in ('value', 'halfbar', 'top_cap_y_pixel', 'bottom_cap_y_pixel')}
    result['exchange_background_upper_bound'] = .05 + 20*peak['t_ms']/1000
    return result


def paired_readout(path, rows, historical_csv):
    """Audit the seven already-archived spin points against all 30 red markers."""
    image = read_artwork(path)
    ink = (image == (42, 156, 140)).all(axis=2)
    red = (image == PUMP_COLOR).all(axis=2)
    white = (image == (255, 255, 255)).all(axis=2)
    phonon = {r['marker_index']: r for r in rows}
    with historical_csv.open() as stream:
        existing = [r for r in DictReader(stream) if r['series'] == 'pe_on']
    audited = []
    for old in existing:
        i = int(old['marker_index'])
        right = int(phonon[i]['x_pixel']+33.5)
        bands = intervals(cap_end_rows(ink, right, -1))
        centers = []
        for name in ['top_cap_y_pixel', 'bottom_cap_y_pixel']:
            old_center = float(old[name])
            hits = [(lo, hi) for lo, hi in bands if hi-lo+1 >= 5 and
                    abs((lo+hi)/2-old_center) <= 10]
            if len(hits) != 1:
                raise ValueError(f'Ambiguous spin cap near index {i} at y={old_center}.')
            lo, hi = hits[0]
            if hi-lo+1 in (17, 18):
                center = (lo+hi)/2
                centers.append((center, center))
            elif i == 18 and name == 'bottom_cap_y_pixel' and (lo,hi) == (655,667):
                # Red overprint obscures the bottom of this cap. White immediately
                # above the full upper edge pins the center to 8 or 8.5 px below.
                assert white[lo-1, right-2] and red[hi+1, right-2]
                centers.append((lo+8, lo+8.5))
            else:
                raise ValueError(f'Unexpected partly covered cap at index {i}.')
        (top_lo, top_hi), (bottom_lo, bottom_hi) = centers
        scale = 2326.-541.5
        pe_lo = (2326.-(top_hi+bottom_hi)/2)/scale
        pe_hi = (2326.-(top_lo+bottom_lo)/2)/scale
        bar_lo = (bottom_lo-top_hi)/(2*scale)
        p = phonon[i]
        audited.append({
            'marker_index':i, 't_ms':p['t_ms'],
            'Pe_min_from_raster':pe_lo, 'Pe_max_from_raster':pe_hi,
            'n_on':p['value'], 'n_minus_Pe_min_from_raster':p['value']-pe_hi,
            'n_minus_Pe_max_from_raster':p['value']-pe_lo,
            'n0_plus_idle_heating':.05+.020*p['t_ms'],
            'sum_of_plotted_halfbars_min':p['halfbar']+bar_lo
        })
    return audited


def write_csv(path, rows):
    with path.open('w', newline='') as stream:
        writer = DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('source', type=Path)
    parser.add_argument('--output', type=Path, default=Path(__file__).resolve().parent/'inputs/fig2_all_phonons.csv')
    parser.add_argument('--peak-output', type=Path,
                        help='Optionally export the early spin and motion readings and exchange bound to JSON.')
    parser.add_argument('--paired-output', type=Path,
                        help='Optionally export the seven originally legible spin readings paired with motion.')
    parser.add_argument('--historical-csv', type=Path,
                        default=Path(__file__).resolve().parent/'inputs/cheng_figure2.csv',
                        help='Original visible-cap table used to select the seven spin samples.')
    args = parser.parse_args()
    rows = digitize(args.source)
    write_csv(args.output, rows)
    print('Wrote', len(rows), 'pump-on phonon points.')
    print('Largest shape vs cap midpoint discrepancy (pixels):',
          max(abs(r['y_pixel'] - r['shape_y_pixel']) for r in rows))
    if args.peak_output:
        peak = next(r for r in rows if r['marker_index'] == 3)
        args.peak_output.write_text(json.dumps(peak_readout(args.source, peak), indent=2)+'\n')
    if args.paired_output:
        write_csv(args.paired_output, paired_readout(args.source, rows, args.historical_csv))
