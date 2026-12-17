"""Reproduce article estimates from aggregate data. Run with Python 3.12."""
import argparse
import csv
import hashlib
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent


def verify():
    entries = (ROOT / 'SHA256SUMS').read_text(encoding='utf-8').splitlines()
    for line in entries:
        digest, rel = line.split('  ', 1)
        if hashlib.sha256((ROOT / rel).read_bytes()).hexdigest() != digest:
            raise ValueError('Checksum mismatch in ' + rel)
    print('Verified', len(entries), 'files.', flush=True)


def run(script, *args):
    print('Running', script, flush=True)
    subprocess.run([sys.executable, '-B', script, *args], cwd=ROOT, check=True)


def schedule(dest):
    """Figure 1. A legal use window for each of twenty individual slots."""
    items = []
    for policy, total in [('S', 20), ('C', 210), ('P', 400)]:
        cells = [(policy, k, b, int(k == b if policy == 'S' else k <= b if policy == 'C' else True))
                 for k in range(1, 21) for b in range(1, 21)]
        if sum(t[-1] for t in cells) != total:
            raise ValueError('Incorrect number of available cells')
        items.extend(cells)
    with (dest / 'Figure_1.csv').open('w', newline='', encoding='utf-8') as f:
        csv.writer(f).writerows([('policy', 'slot', 'block_of_ten', 'available'), *items])


def rows(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.reader(f))


def article_checks(target):
    def number(x):
        return float(x.replace('−', '-'))
    for i, file, start in [(1, 'quota/Table_1_Figure_3ab.csv', 1),
                            (2, 'composition/Table_2.csv', 3)]:
        table = rows(ROOT / 'reference' / f'Table_{i}.csv')[1:]
        data = rows(target / file)[1:]
        for x, y in zip(table, data, strict=True):
            expected = [number(v) for v in x[-5:-1]]
            observed = [round(float(v), 3) for v in y[start:start + 4]]
            if expected != observed or x[-1].replace(' ', '') != '/'.join(y[start + 4:start + 6]):
                raise ValueError(f'Table {i} mismatch at {x[0]}')
        print(f'All {len(table)} rows of Table {i} agree after rounding.')
    for file, expected in [
        ('quota/Figure_3d.csv', [(2.137, 3.052), (2.222, 3.044), (-0.046, 5.312)]),
        ('composition/Figure_4c.csv', [(3.141, 5.668), (0.595, 0.982), (-1.941, -0.779), (-0.027, 0.223)])]:
        data = rows(target / file)[1:]
        end = 4 if '3d' in file else 6
        observed = [tuple(round(float(v), 3) for v in r[end-2:end]) for r in data]
        if observed != expected:
            raise ValueError('Interval mismatch in ' + file)
        if end == 6 and [r[-1] for r in data] != ['simultaneous'] + ['pointwise'] * 3:
            raise ValueError('Incorrect interval family')
        print('Checked intervals in', file)
    for row in rows(ROOT / 'index.csv')[1:]:
        for item in row[2].split('|'):
            if not (target / item).is_file():
                raise FileNotFoundError(item)
    print('All files listed in index.csv are available.')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, default=ROOT / 'results', help='New output folder')
    parser.add_argument('--full', action='store_true', help='Also replay the underlying aggregate analyses')
    parser.add_argument('--check-only', action='store_true', help='Check manifests and plan locks only')
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError('Use Python without -O or -OO.')
    verify()
    if args.check_only:
        run('source/run_aggregate.py', '--check-only')
        return
    dest = args.out.resolve()
    if dest.exists() or any(p in dest.parents for p in (ROOT/'source', ROOT/'reference')):
        raise FileExistsError('Choose a new output folder outside source and reference.')
    dest.mkdir(parents=True)
    schedule(dest)
    run('quota_results.py', '--input', 'source/quota.zip', '--horizons', 'source/horizon/replay.csv',
        '--out', dest/'quota')
    run('composition.py', '--input', 'source', '--out', dest/'composition')
    run('model.py', '--out', dest/'model')
    run('supplement_figures.py', '--input', dest/'composition', '--out', dest/'figures')
    run('article_figures.py', '--input', dest, '--out', dest/'figures')
    article_checks(dest)
    run('check_supplement.py', dest)
    if args.full:
        run('independent_stats.py')
        run('independent_theory.py')
        run('source/run_aggregate.py', '--output', dest/'aggregate')
    else:
        run('source/run_aggregate.py', '--check-only')
    print('Completed aggregate reproduction in', dest)


if __name__ == '__main__':
    main()

