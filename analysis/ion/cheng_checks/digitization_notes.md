## Digitizing the trapped-ion measurements

The 30 pump-on phonon points in Fig. 2 of Cheng et al. are sufficient to refit the oscillation without selecting for visible symmetric error bars. The arXiv v1 figure is embedded as a 3950 × 2800 raster with seven distinct colors. The pump-on phonon pentagon in the legend supplies the shape template. The algorithm finds its shoulders at each of the 30 acquisition positions across the plot. It reads both horizontal error-bar locations separately. Where a plotted curve covers a bar, a 17–18 pixel high, fully colored stop at the unobstructed end or coincident stops at both ends identify its position. For the two points adjacent to the frame only the inward end is visible. The midpoint of the two caps and the independently detected pentagon center differ by at most one vertical pixel, equivalent to 0.00058 phonon. The 21 earlier two-cap centers change by at most 0.00030 phonon. The span of the plotted half-widths over all 30 measurements is 0.035–0.224 phonon. The authors do not specify the confidence convention of these Fig. 2 bars.

The labeled horizontal ticks at 0, 1 and 2 ms are centered at x = 365.5, 1936.5 and 3508.5 pixels, respectively. Use the labeled scale for the primary fit. The first and last centers map to 0.00509 and 2.000 ms. If a uniformly spaced grid of exactly 0–2 ms is substituted, assuming a nominal origin unavailable in the published acquisition record, the equal-weight free-phase frequency changes from 2.03286 to 2.02805 kHz. This is a timing sensitivity, not a measured calibration uncertainty. Excluding the two endpoints has negligible effect at the 0.001 kHz scale.

At index 3, a curve covers part of the lower spin cap on its left. Its complete right edge gives a spin excitation of 0.91594 with plotted half-width 0.01233. The phonon occupation is 0.86839 with half-width 0.14265 and the pump-off occupation is 0.04924 with half-width 0.03181. The seven original spin points with identifiable cap pairs tend to have high spin excitation, so they are a restricted sample. At index 18 an overlaid red cap hides the bottom edge of the green cap. Its 17–18 pixel calibrated stroke width gives the small raster interval reported in the CSV. The maximum deviation in the seven paired measurements from the predicted excitation imbalance is 0.66 times the sum of the plotted spin and phonon half-widths. This compares to graphical error bars, with no covariance or independent confidence level.

To reproduce from the original arXiv PDF (Python with NumPy, SciPy, Pillow and PyMuPDF):

```bash
python cheng_fig2_digitize.py cheng_arxiv_2510.23050v1.pdf \
  --output inputs/fig2_all_phonons.csv \
  --peak-output inputs/fig2_peak_check.json \
  --paired-output inputs/fig2_pair_check.csv
```

The printed version embeds a downsampled version of the same figure, 2047 × 1451 pixels. Comparing the full masks of the red series after reducing the arXiv raster to the publication resolution gives an intersection over union of 0.977 at zero alignment shift. Both versions show the same marker geometry.
