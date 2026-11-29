"""Test the population difference conserved by the anti-Jaynes–Cummings model.

Usage: python pair_invariant.py path/to/cheng_figure2.csv
"""
import argparse
import csv
import sys


def comparison(source):
    organized = {}
    for marker in csv.DictReader(source):
        organized.setdefault(int(marker['marker_index']), {})[marker['series']] = marker
    for index, series in sorted(organized.items()):
        if 'n_on' not in series or 'pe_on' not in series:
            continue
        n, pe = series['n_on'], series['pe_on']
        t = float(n['t_ms'])
        observed = float(n['value'])-float(pe['value'])
        expected = .05+.020*t
        yield [index,t,observed,expected,observed-expected,float(n['halfbar'])+float(pe['halfbar'])]


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input',type=argparse.FileType('r'))
    args = parser.parse_args()
    writer = csv.writer(sys.stdout)
    writer.writerow(['marker','t_ms','observed_n_minus_Pe','predicted_n_minus_Pe',
                     'difference','sum_of_plotted_halfbars'])
    writer.writerows(comparison(args.input))
