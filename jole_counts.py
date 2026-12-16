"""Rebuild the frequency ledger on stdout. Check the regression windows on stderr."""
import csv
import sys
from pathlib import Path
import numpy as np
from study import D, Y, F, bins, counts


def series():
    yield 'CELEX', F
    with Path('results/bnc_counts.csv').open() as f:
        data = list(csv.DictReader(f))
    for weight in ('0', '0.5'):
        rates = {r['verb']: float(r['rate']) for r in data if r['mixed_weight'] == weight}
        yield 'BNC' + weight, np.array([rates[v] for v in D['verb']])


def regression(centres, histories):
    rates = []
    for row in histories:
        n = 3 if row[-1] else 2
        rates.append(-np.polyfit([800, 1100, 2000][:n], np.log(row[:n]), 1)[0])
    return np.polyfit(np.log(centres), np.log(rates), 1)[0]


def main():
    writer = csv.writer(sys.stdout)
    writer.writerow(['series','class_original_number','lower','centre','upper','800','1100','2000','inferred_1100','verbs_inferred'])
    for label, freq in series():
        x, b = bins(freq)
        edges = np.linspace(np.log10(freq.min()*.99), np.log10(freq.max())+.001, 7)
        hist = counts(Y, b).T
        for j, row in enumerate(hist):
            inferred = D['verb'][(b == j) & (D['assumed_middle'] == 1)]
            writer.writerow([label, 6-j, *10**np.array([edges[j], x[j], edges[j+1]]),
                             *row, len(inferred), ' '.join(inferred)])
        assert list(D['verb'][(b == 0) & (Y[2] == 1)]) == ['slink']
        for mask in (np.arange(6) < 4, hist[:,0] > hist[:,2]):
            c = hist[mask].copy()
            centres = 10**x[mask]
            full = regression(centres, c)
            c[0] -= 1
            omitted = regression(centres, c)
            print(label, len(c), int(c[:,0].sum()+1), full, omitted, file=sys.stderr)
            if np.array_equal(mask, hist[:,0] > hist[:,2]):
                break
    print('Early and late losses', *(Y[:-1]-Y[1:]).sum(axis=1), file=sys.stderr)


if __name__ == '__main__':
    main()
