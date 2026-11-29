"""Digitize Lu et al., PRL 119, 150502 (2017), Fig. 4(a), from the publisher-layout PDF.

Run: python digitize.py Lu2017.pdf [figure4a.csv]
Input: https://schusterlab.stanford.edu/static/pdfs/Lu2017.pdf
The experimental map is a separate PDF image underneath the vector labels.
"""
import argparse
import hashlib
import io
from pathlib import Path

import fitz
import numpy as np
from PIL import Image
from scipy.spatial import cKDTree


def coordinate(centers, tick_a, value_a, tick_b, value_b):
    return value_a + (centers - tick_a) * (value_b - value_a) / (tick_b - tick_a)


def extract(paper):
    expected = '00606834a346020fa6b06f691d3dffc4ffb87f0c00dd262b9255782d429ff395'
    if hashlib.sha256(paper.read_bytes()).hexdigest() != expected:
        raise ValueError("Use the publisher-layout PDF with the SHA-256 in README.md.")
    with fitz.open(paper) as doc:
        info = {i['xref']: i for i in doc[2].get_image_info(xrefs=True)}
        def pixels(xref):
            return np.asarray(Image.open(io.BytesIO(doc.extract_image(xref)['image'])).convert('RGB')).astype(float)
        measured, colorbar = pixels(59), pixels(64)
        bounds, bar_bounds = info[59]['bbox'], info[64]['bbox']
    def centers(start, end, n):
        return start + (np.arange(n) + 0.5) * (end-start) / n
    x = coordinate(centers(bounds[0], bounds[2], measured.shape[1]), 368.201, 4785., 398.414, 4790.)
    y = coordinate(centers(bounds[1], bounds[3], measured.shape[0]), 80.589, 5345., 60.869, 5350.)
    palette = np.median(colorbar[:, 4:16], axis=1)
    values = coordinate(centers(bar_bounds[1], bar_bounds[3], len(palette)), 138.379, .1, 50.831, .9)
    _, rows = cKDTree(palette).query(measured)
    intensity = values[rows]
    # Remove map edges, then average 4 x 4 native raster pixels per sample.
    # Keep only Fig. 4(a). The authors' simulation is PDF image 63 and is never loaded.
    xs = x[3:363].reshape(-1,4).mean(axis=1)
    ys = y[4:236].reshape(-1,4).mean(axis=1)
    binned = intensity[4:236,3:363].reshape(len(ys),4,len(xs),4).mean(axis=(1,3)).T
    return xs, ys[::-1], binned[:,::-1]


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('paper', type=Path)
    parser.add_argument('output', type=Path, nargs='?', default=Path(__file__).with_name('figure4a.csv'))
    args = parser.parse_args()
    x,y,z = extract(args.paper)
    xx,yy = np.meshgrid(x,y,indexing='ij')
    np.savetxt(args.output, np.column_stack([xx.ravel(), yy.ravel(), z.ravel()]),
               header='flux_MHz,probe_MHz,normalized_transmission',comments='',delimiter=',',fmt='%.8f')
