"""Locate the dressed sum line of Koenig et al., DOI 10.1103/3pf2-8n9b.
Optionally rebuild the contrast table from the original Fig. 3(a) .dat file.
Without arguments, check the distributed 301-point derived table.
"""
from pathlib import Path
import argparse
import json
import numpy as np
from scipy.ndimage import gaussian_filter1d

root=Path(__file__).resolve().parent
table=root/'inputs/koenig_contrast.csv'
fa, fb, shift = 6.704, 5.573, -.009158  # GHz, static frequencies and cross-Kerr shift

def from_native(source):
    values=np.loadtxt(source, delimiter=',')
    if values.shape[0] != 601*301:
        raise ValueError('Fig. 3(a) should have 301 pump settings and 601 probe settings.')
    probe=values[:601,0]/1e9
    local=np.abs(probe-fa)*1000   # MHz
    spectra=values[:,3].reshape(301,601)
    core=spectra[:,local<=.5].mean(axis=1)
    side=spectra[:,(local>=3)&(local<=6)].mean(axis=1)
    # The repeated file coordinate does not contain pump frequency. This grid is
    # independently specified in the acquisition script in the author's archive.
    freq=np.linspace(12.250,12.280,301)
    np.savetxt(table,np.column_stack([freq,core,side]),delimiter=',',comments='',
               header='pump_GHz,core_mean_dB,flank_mean_dB',fmt='%.13g')

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--raw',type=Path,help='2020_10_01_03.28.00_Q1_modulation_sweep_sum_freq.dat')
    args=parser.parse_args()
    if args.raw: from_native(args.raw)
    f,core,side=np.loadtxt(table,delimiter=',',skiprows=1,unpack=True)
    dip=f[np.argmin(gaussian_filter1d(core-side,sigma=2))]
    print(json.dumps({'contrast_minimum_GHz':dip,'bare_sum_GHz':fa+fb,
                      'dressed_sum_GHz':fa+fb+shift,
                      'difference_MHz':1000*(dip-(fa+fb+shift))},indent=2))
