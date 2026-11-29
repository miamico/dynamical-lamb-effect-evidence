"""Reanalyse Cheng et al. (arXiv:2510.23050v1), Figs. 3 and S1.

python cheng_joint.py                 # use included figure measurements
python cheng_joint.py --pdf ion.pdf   # repeat digitization in original artwork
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


HERE = Path(__file__).resolve().parent
PATHS = {'a': [('0',(38,70,82)),('1',(42,156,140))],
         'c': [('0',(38,70,82)),('1',(42,156,140))],
         'd': [('+',(232,195,107)),('-',(230,110,80))]}
# Pixel positions of the axis origins, pixels per ordinate unit, graph area.
AXES = {'a': (463.5,700.5,1016,100,1300),
        'c': (463.5,2665,2032,1455,2660),
        'd': (2472.5,2665,1161,1455,2662)}


def read_csv(name):
    with (HERE/name).open() as stream:
        return list(csv.DictReader(stream))


def write_csv(name, data):
    with (HERE/name).open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(data[0]))
        writer.writeheader()
        writer.writerows(data)


def embedded_image(doc, page, dimensions):
    from PIL import Image
    obj = next(x[0] for x in doc[page].get_images() if x[2:4] == dimensions)
    return np.asarray(Image.open(io.BytesIO(doc.extract_image(obj)['image'])).convert('RGB'))


def strips(mask, min_rows):
    return [s[0] for s in find_objects(label(mask)[0])
            if s[0].stop-s[0].start >= min_rows]


def midpoint(interval):
    return (interval.start + interval.stop-1)/2


def horizontal_caps(image, contact, inward, color):
    found = np.zeros(image.shape[0], dtype=bool)
    for x in range(contact-2, contact+3):
        edge = np.all(image[:,x] == color, axis=1)
        interior = np.all(image[:,x+6*inward] == color, axis=1)
        exterior = np.any(image[:,x-inward] != color, axis=1)
        found |= edge & interior & exterior
    return found


def fig3_points(image):
    data = []
    for panel, branches in PATHS.items():
        x_zero, y_zero, scale, low, high = AXES[panel]
        # Endpoints overlap the frame. The interference calculation needs only i=7.
        indices = [7] if panel == 'd' else range(1,14)
        for branch, color in branches:
            for i in indices:
                left = round(x_zero-19.2+111.36*i)
                right = left+65
                caps = horizontal_caps(image,left,1,color) & horizontal_caps(image,right,-1,color)
                caps[:low], caps[high:] = False, False
                bands = strips(caps,3)
                if len(bands) != 2:
                    continue
                top, bottom = map(midpoint,bands)
                x_center = (left+right)/2
                data.append(dict(panel=panel, branch=branch, marker=i,
                                 t_ms=(x_center-x_zero)/2620,
                                 value=(y_zero-(top+bottom)/2)/scale,
                                 plotted_halfbar=(bottom-top)/(2*scale),
                                 x_center=x_center, cap_top_y=top, cap_bottom_y=bottom))
    return data


def s1_points(image):
    # The black border at x=4207+475*i gives each fitted blue bar's ordinate.
    # x=4240+475*i crosses the error-bar caps. The leading cap is always visible.
    y_zero, scale = 2465.0, (2465.0-494.5)/0.8
    data = []
    for i, state in enumerate(['g0','e1','g1','g2','e0','e2']):
        start = 500 if i == 0 else 1950
        def upper_border(x):
            black = (image[:,x] == 0).all(axis=1)
            black[:start], black[2473:] = False,False
            return midpoint(strips(black,4)[0])
        center = upper_border(4207+475*i)
        cap = upper_border(4240+475*i)
        data.append(dict(state=state, population=(y_zero-center)/scale,
                         plotted_halfbar=(center-cap)/scale, bar_top_y=center, upper_cap_y=cap))
    return data


def s1_scan_point(image):
    # The cyan blue-sideband marker near 46 microseconds. Both cap strips span
    # x=982..1048. A same-color curve crosses the upper cap, but the first
    # full-width 18-row strip is visible and matches the lower cap thickness.
    cyan = (42,156,140)
    full = np.all(image[2220:2370,982:1049] == cyan,axis=(1,2))
    first = next(span for span in strips(full,15))
    last = strips(full,15)[-1]
    top, bottom = 2220+midpoint(first),2220+midpoint(last)
    y0, units = 2465., 2297.5
    return [dict(t_us=(1015-481.5)/11.68, p_g_post=(y0-(top+bottom)/2)/units,
                 plotted_halfbar=(bottom-top)/(2*units), cap_top_y=top, cap_bottom_y=bottom)]


def fit_frequency(rows, weighted):
    t, y, bar = np.array([[float(row[key]) for key in ('t_ms','value','plotted_halfbar')]
                          for row in rows]).T
    slow = rows[0]['branch'] == '0'
    spin = rows[0]['panel'] == 'a'
    def residual(params):
        f, damping, amp, offset = params
        theory = offset - amp*np.exp(-damping*t)*np.cos(2*np.pi*f*t)
        return (theory-y)/(bar if weighted else 1)
    low = [.65 if slow else 1.6,0,.2 if spin else .1,-.4 if spin else .03]
    high = [1.5 if slow else 2.8,3,.8 if spin else .6,.4 if spin else .7]
    init = [1.1 if slow else 2.15,.2,.5 if spin else .25,0 if spin else .25]
    return float(least_squares(residual,init,bounds=(low,high)).x[0])


def report(rows, bars, scan):
    f = 2*1.92*j1(np.array([.5822,1.5]))
    result = {'fig3_ideal_population_kHz': f.tolist(), 'fig3_ideal_ratio': f[1]/f[0]}
    for panel in ('a','c'):
        branches = [[r for r in rows if (r['panel'],r['branch']) == (panel,b)] for b in ('0','1')]
        summary = {'number_markers':list(map(len,branches))}
        for weighting in (False,True):
            fits = [fit_frequency(series,weighting) for series in branches]
            summary['weighted' if weighting else 'unweighted'] = {'frequency_kHz':fits,'ratio':fits[1]/fits[0]}
        result['fig3'+panel] = summary
    plus,minus = [next(r for r in rows if (r['panel'],r['branch'])==('d',b)) for b in ('+','-')]
    result['fig3d'] = {'t_ms':float(plus['t_ms']),
                       'projected_phonon_difference':float(plus['value'])-float(minus['value']),
                       'ideal_difference':float(np.prod(np.sin(np.pi*f*float(plus['t_ms']))))}
    pop = {r['state']:float(r['population']) for r in bars}
    m = float(scan[0]['p_g_post'])
    result['s1'] = {'population_minor':pop['g0']*pop['e1']-pop['e0']*pop['g1'],
                    'reconstructed_mean_n':pop['e1']+pop['g1']+2*(pop['g2']+pop['e2']),
                    'lower_abs_rho_g0_e1':float(np.sqrt((pop['g0']-m)*(pop['e1']-m))),
                    'PPT_upper_abs_rho_g0_e1':float(np.sqrt(pop['g1']*pop['e0']))}
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--pdf',type=Path)
    args = parser.parse_args()
    if args.pdf:
        import fitz
        with fitz.open(args.pdf) as doc:
            write_csv('cheng_fig3.csv',fig3_points(embedded_image(doc,4,(4167,3000))))
            supplement = embedded_image(doc,10,(7200,2800))
            write_csv('cheng_s1.csv',s1_points(supplement))
            write_csv('cheng_s1_scan.csv',s1_scan_point(supplement))
    print(json.dumps(report(read_csv('cheng_fig3.csv'),read_csv('cheng_s1.csv'),
                            read_csv('cheng_s1_scan.csv')),indent=2))
