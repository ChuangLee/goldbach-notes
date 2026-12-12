"""Fit trends in the dyadic summaries and plot the four measured compression curves."""
import csv
import os
from tempfile import TemporaryDirectory
import numpy as np


def read(name):
    with open(name) as f:
        return list(csv.DictReader(f))


def exponent(logx, logy):
    return float(np.polyfit(logx, logy, 1)[0])


def fits():
    bins = read('dyadic.csv')
    rows = []
    for start in (12, 16, 20):
        data = [r for r in bins if int(r['k']) >= start and int(r['last']) == 2**(int(r['k'])+1)-2]
        if len(data) < 2:
            continue
        log_n = np.array([(int(r['k'])+0.5)*np.log(2) for r in data])
        mae, rms, sd = (np.log([float(r[key]) for r in data]) for key in ('mae', 'rmse', 'sd'))
        rows.append(dict(first_k=start, last_k=data[-1]['k'], theta_mae=exponent(log_n, mae),
                         theta_rms=exponent(log_n, rms), theta_sd=exponent(log_n, sd),
                         theta_mae_times_logN=exponent(log_n, mae+np.log(log_n))))
    if rows:
        with open('fits.csv', 'w', newline='') as f:
            writer = csv.DictWriter(f, fieldnames=rows[0].keys())
            writer.writeheader()
            writer.writerows(rows)


def figure():
    # Keep the font cache in the experiment directory even on a read-only home.
    with TemporaryDirectory(dir='.') as cache:
        os.environ['MPLCONFIGDIR'] = os.path.abspath(cache)
        import matplotlib
        matplotlib.use('Agg')
        from matplotlib import pyplot as plt
        matplotlib.rcParams['svg.hashsalt'] = 'E1'
        rows = read('compression.csv')
        windows = sorted({int(r['X']) for r in rows})
        fig, (left, right) = plt.subplots(1, 2, figsize=(10, 4.5), width_ratios=(1.65, 1),
                                          layout='constrained')
        floor = []
        for x, color, marker in zip(windows, ['#333333', '#cc6500', '#008672', '#3756a2'],
                                    ['o', 's', '^', 'D']):
            data = [r for r in rows if int(r['X']) == x and r['w'] != '1']
            values = [float(r['E']) for r in data]
            steps = np.arange(len(data))
            left.plot(steps[:-1], values[:-1], marker=marker, markersize=3,
                      color=color, label=f'$10^{int(np.log10(x))}$', linewidth=1.6)
            left.plot(steps[-2:], values[-2:], linestyle=':', marker=marker, markersize=3, color=color)
            floor.append(100*np.sqrt(values[-1]))
        ticks = [i for i, r in enumerate(data) if r['w'] in ('2', '5', '11', '23', '41', '59', '79', '97', 'inf')]
        left.set_xticks(ticks, [data[i]['w'].replace('inf', 'HL') for i in ticks])
        left.set(xlabel='Prime cutoff w (one step per prime)', ylabel='Relative mean squared error',
                 yscale='log', title='Error after each sieve layer')
        left.legend(title='Window limit X', frameon=False, loc='upper right', ncol=2)
        right.loglog(windows, floor, color='#3756a2', marker='o')
        for x, value in zip(windows, floor):
            right.annotate(f'{value:.3g}%', (x, value), xytext=(0, 9),
                           textcoords='offset points', ha='center', fontsize=9)
        right.set(xlabel='Window limit X', ylabel='Relative RMS error (%)', title='Full HL residual')
        right.set_ylim(min(floor)*0.7, max(floor)*1.75)
        right.set_xlim(min(windows)/1.7, max(windows)*1.7)
        for ax in (left, right):
            ax.grid(True, which='major', alpha=.22)
            ax.spines[['right', 'top']].set_visible(False)
        fig.savefig('compression.svg', metadata={'Date': None})
        plt.close(fig)
        print('relative_RMS_floor_exponent=', exponent(np.log(windows), np.log(floor)))


if __name__ == '__main__':
    fits()
    figure()
