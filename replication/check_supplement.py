"""Check all displayed table rows against independently generated numeric columns."""
import csv
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def rows(path):
    with path.open(encoding='utf-8-sig', newline='') as stream:
        return list(csv.reader(stream))[1:]


def pct(x):
    return 100 * float(x)


def select(n, i, raw):
    """Return the first printed field to compare, then numeric values in display order."""
    x = raw[i]
    if n == 1:
        return 3, x[3:]
    if n in (2, 8, 10, 17, 18, 20, 24):
        return 1, x[1:]
    if n == 3:
        return 1, x[1:5] + x[6:]
    if n in (4, 5):
        return 1, x[1:numeric_count(n)] + [20] + x[numeric_count(n):]
    if n == 6:
        a, b = raw[2*i:2*i+2]
        return 0, a[:2] + a[5:8] + b[6:8]
    if n in (7, 28):
        return 0, x
    if n in (9, 16):
        return 0, [pct(x[0])] + x[1:]
    if n == 11:
        return 0, x[:8] + [200, x[8]]
    if n == 12:
        return 1, x[5:8] + [pct(x[8])] + x[9:]
    if n == 13:
        return 1, [pct(x[1])] + x[2:7]
    if n == 14:
        return 1, [x[0], x[3]] + x[5:9]
    if n == 15:
        x = [r for r in raw if r[1] == '4'][i]
        return 1, x[2:8] + [20] + x[8:]
    if n == 19:
        return 1, [x[2]] + x[3:5] + raw[i+4][3:5] + raw[i+8][3:5]
    if n == 21:
        spread = pct(x[0])
        top = [15-spread, 15+spread] if spread else [15]
        return 0, top + [pct(x[1])] + x[2:]
    if n == 22:
        return 1, [pct(x[1])] + x[2:]
    if n == 23:
        return 1, x[1:7]
    if n in (25, 26):
        start = n - 24
        return start, [pct(x[start]), pct(x[start+1])] + x[start+2:]
    if n == 27:
        return 2, x[2:]
    raise ValueError(n)


def numeric_count(n):
    # Insert the denominator of a 20-week comparison after the positive-week count.
    return 7 if n == 4 else 5


def compare(n, i, cells, expected):
    printed = []
    for cell in cells:
        field = cell.replace('−', '-').replace(', ', ' ').replace(',', '')
        printed += re.findall(r'-?\d+(?:\.\d+)?', field)
    for label, observed in zip(printed, expected, strict=True):
        decimals = len(label.partition('.')[2])
        if round(float(observed), decimals) != float(label):
            raise ValueError(f'Table S{n}, data row {i+1}: displayed {label}, calculated {observed}')
    return len(printed)


def check(dest):
    files = {name: dest / paths.split('|')[0] for name, _, paths in rows(HERE/'index.csv')}
    observations = 0
    quantities = 0
    for n in range(1, 29):
        raw = rows(files[f'Table S{n}'])
        printed = rows(HERE/'reference'/f'Table_S{n}.csv')
        for i, cells in enumerate(printed):
            start, values = select(n, i, raw)
            if n == 1 and cells[1:3] != raw[i][1:3]:
                raise ValueError('Table S1 date mismatch')
            if n == 3 and cells[5] != raw[i][5]:
                raise ValueError('Table S3 choice mismatch')
            quantities += compare(n, i, cells[start:], values)
            observations += 1
    forecast = rows(dest/'quota/S4_S9_sensitivity.csv')[-1]
    nested = next(r for r in rows(dest/'composition/S12_S13_pointwise.csv') if r[:2] == ['nestD', '4'])
    for section, data, expected in [('S4', forecast, [-0.501, 0.044]), ('S12', nested, [0.995, 1.745])]:
        if [round(float(v), 3) for v in data[-2:]] != expected:
            raise ValueError(section + ' interval mismatch')
    print(f'Checked all 28 supplementary tables: {observations} rows, {quantities} numeric entries.')
    print('S4 forecast and S12 nested-score interval endpoints verified.')


if __name__ == '__main__':
    check(Path(sys.argv[1]))

