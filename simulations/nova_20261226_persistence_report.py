"""Regenerate the summary table (stdout) and optionally the figure."""
import argparse
import csv
import json
from pathlib import Path
import sys

from nova_20261226_persistence import ARMS, METRICS, FIELDS


def table(results):
    w = csv.writer(sys.stdout, lineterminator='\n')
    w.writerow(('environment', 'dt', 'seed', 'blocks', 'arm', 'measure', 'mean',
                'live_minus_arm', 'lower95', 'upper95'))
    for d in results:
        for arm in ARMS:
            for name in METRICS:
                diff = d['live_minus'][arm][name] if arm != 'live' else ['', '', '']
                w.writerow((d['field'], d['dt'], d['seed'], d['blocks'], arm,
                            name, d['arms'][arm][name], *diff))


def plot(results):
    import matplotlib as mpl
    import matplotlib.pyplot as plt
    mpl.rcParams.update({'svg.hashsalt': 'persistence', 'svg.fonttype': 'none',
                         'font.family': 'DejaVu Sans', 'font.size': 10,
                         'text.color': '#1f3548', 'axes.labelcolor': '#1f3548',
                         'xtick.color': '#425969', 'ytick.color': '#1f3548'})
    fig, ax = plt.subplots(figsize=(10, 4.8))
    fig.subplots_adjust(left=.24, right=.97, top=.70, bottom=.18)
    fig.text(.04,.89,'When does steering help a pair stay together?',fontsize=17,weight='bold')
    fig.text(.04,.81,'Live minus control, mean time before separation through 24 units. Positive favors live.')
    ax.axvline(0,color='#90a0ab', lw=1.2)
    for j, (arm, label, c) in enumerate([('exchange','Exchanged replay','#006b66'),
                                         ('pooled','Pooled inputs','#b24426')]):
        for y, r in zip([2,1,0], results[:3]):
            m, lo, hi = r['live_minus'][arm]['lifetime']
            ax.errorbar(m, y+.13-.26*j, xerr=[[m-lo],[hi-m]], color=c, fmt='o', ms=7,
                        capsize=4, lw=2, label=label if y == 2 else None)
    ax.set_yticks([2,1,0],labels=['High signal = danger','Unrelated field','High signal = safety'])
    ax.set_ylim(-.5,2.5)
    ax.set_xlabel('Difference in simulated time units')
    ax.set_axisbelow(True)
    ax.grid(axis='x',color='#e1e7ed')
    ax.legend(loc='lower center',bbox_to_anchor=(.5,1),ncol=2,frameon=False)
    ax.spines[:].set_visible(False)
    fig.text(.04,.035,'1,024 paired trials per condition  /  95% bootstrap intervals over 512 two-world blocks')
    fig.savefig(Path(__file__).with_suffix('.svg'), metadata={'Date':None})
    return fig


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--plot', action='store_true')
    ap.add_argument('directory', type=Path)
    args = ap.parse_args()
    rows = [json.loads((args.directory/(name+'.json')).read_text())
            for name in (*FIELDS, 'fine')]
    assert [(r['field'], r['dt']) for r in rows] == [(n, .01) for n in FIELDS]+[('aligned', .005)]
    assert all(r['seed'] == 45002 and r['blocks'] == 512 for r in rows)
    table(rows)
    if args.plot:
        plot(rows)
