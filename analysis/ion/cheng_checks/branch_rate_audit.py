"""Reproduce the absolute Cheng Fig. 3 rates and the control-interference contrast.

Place this script in cheng_checks/ alongside cheng_joint.py and cheng_fig3.csv.
The input is the published-figure digitization, not unbinned experimental data.
Run: python cheng_checks/branch_rate_audit.py
"""

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.special import j1

from cheng_joint import fit_frequency


def audit(figure_data):
    with figure_data.open() as stream:
        rows = list(csv.DictReader(stream))
    amplitudes = [0.5822, 1.5]
    nominal = 2 * 1.92 * j1(amplitudes)
    by_observable = {}
    for panel, observable in (('a', 'control_projected_spin_z'),
                              ('c', 'control_projected_mean_phonon_number')):
        branches = []
        for branch_id, target in enumerate(nominal):
            branch = [r for r in rows if r['panel'] == panel and r['branch'] == str(branch_id)]
            unweighted = fit_frequency(branch, weighted=False)
            weighted = fit_frequency(branch, weighted=True)
            leave_one_out = [fit_frequency(branch[:k] + branch[k + 1:], weighted=False)
                             for k in range(len(branch))]
            t = np.array([float(r['t_ms']) for r in branch])
            branches.append({
                'waveform_u': amplitudes[branch_id],
                'retained_markers': len(branch),
                'retained_time_range_ms': [t.min(), t.max()],
                'span_in_nominal_periods': np.ptp(t)*target,
                'nominal_population_kHz': target,
                'fit_population_kHz': unweighted,
                'deviation_percent_of_nominal': 100*(unweighted/target - 1),
                'inverse_squared_halfbar_fit_kHz': weighted,
                'unweighted_leave_one_out_range_kHz': [min(leave_one_out), max(leave_one_out)]
            })
        by_observable[observable] = branches

    spin = np.array([item['fit_population_kHz'] for item in by_observable['control_projected_spin_z']])
    motion = np.array([item['fit_population_kHz'] for item in by_observable['control_projected_mean_phonon_number']])
    projections = {r['branch']:r for r in rows if r['panel'] == 'd'}
    t = float(projections['+']['t_ms'])
    assert t == float(projections['-']['t_ms'])
    values = {p:float(row['value']) for p,row in projections.items()}
    difference = values['+'] - values['-']
    ideal = float(np.prod(np.sin(np.pi*nominal*t)))
    return {
        'frequency_definition': 'population frequency 2G/(2 pi), kHz',
        'fit_choice': 'Separate fixed-zero-phase damped cosines with independent amplitudes, offsets, decay rates and frequencies; equal weights for main results',
        'selection': 'Interior points with both error-bar caps recoverable under the archive selection. The two channels use different time grids.',
        'branch_measurements': by_observable,
        'spin_motion_difference_percent_of_pair_mean': (200*(spin - motion)/(spin + motion)).tolist(),
        'fig3d_checkpoint': {
            'time_ms': t,
            'joint_plus_number': values['+'],
            'joint_minus_number': values['-'],
            'published_graphical_halfwidths_plus_minus': [float(projections['+']['plotted_halfbar']),
                                                           float(projections['-']['plotted_halfbar'])],
            'observed_difference': difference,
            'ideal_balanced_branches_difference': ideal,
            'observed_minus_ideal': difference - ideal,
            'classical_incoherent_branches_prediction': 0.,
            'interpretation': 'Unnormalized joint control-projected means; their difference isolates a control-branch interference matrix element. The ideal value uses the nominal rates, initial vacuum, aligned phases, equal branch amplitudes, and lossless evolution.'
        }
    }


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path, default=Path(__file__).with_name('cheng_fig3.csv'))
    args = parser.parse_args()
    print(json.dumps(audit(args.input), indent=2))
