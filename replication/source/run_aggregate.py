"""Replay archived analyses in an isolated work directory. Requires Python 3.11+."""
from pathlib import Path, PurePosixPath
import argparse
import csv
import hashlib
import io
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile
import zipfile

HERE = Path(__file__).resolve().parent
RUNS = (
    ('quota', 'analyse verify review_theory review_estimates review_ranking '
     'review_cross coverage_price sign_bounds'),
    ('composition', 'check_files test_dp summary'),
    ('', 'comparison tier state_summary verify_audit'),
)
OUTPUTS = {
    'quota/tables': 'model monthly sources fees audit_weeks_full timing maintenance '
                    'intervals paired_calendar posthoc_path',
    'quota/review': 'theory all_weeks by_source phases bootstrap ranking cross',
    'quota': 'coverage_price sign_bounds',
    'composition/results': 'intervals paired groups',
    '': 'comparison tier state_intervals state_means audit_summary grid',
}
CSV_PATHS = [Path(folder) / (stem + '.csv')
             for folder, stems in OUTPUTS.items() for stem in stems.split()]


def expect(ok, message):
    if not ok:
        raise RuntimeError(message)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def check_archive(z):
    expected = {}
    for line in z.read('SHA256SUMS').decode('utf-8-sig').splitlines():
        h, name = line.split('  ', 1)
        p = PurePosixPath(name)
        expect(not p.is_absolute() and '..' not in p.parts and '\\' not in name
               and ':' not in name and p.as_posix() == name, 'Unsafe path ' + name)
        expect(name not in expected, 'Repeated file in manifest ' + name)
        expected[name] = h
    names = z.namelist()
    expect(len(names) == len(set(names)) and set(names) == set(expected) | {'SHA256SUMS'},
           'File list does not match the archive manifest')
    for name, h in expected.items():
        expect(digest(z.read(name)) == h, 'Changed archive member ' + name)


def check_lock(z, name, key, prefix='', fallback=False):
    lock = json.loads(z.read(name).decode('utf-8-sig'))[key]
    for sub, h in lock.items():
        filename = prefix + sub
        if fallback and filename not in z.namelist():
            filename = sub
        expect(digest(z.read(filename)) == h, f'{name} mismatch for {filename}')
    return len(lock)


def prepare(work):
    paths = []
    for line in (HERE / 'SHA256SUMS').read_text('utf-8-sig').splitlines():
        h, name = line.split('  ', 1)
        p = Path(name)
        expect(not p.is_absolute() and '..' not in p.parts and ':' not in name,
               'Invalid relative path ' + name)
        expect(digest((HERE / p).read_bytes()) == h, 'Changed source file ' + name)
        paths.append(p)
    lock_count = 0
    for p in paths:
        if len(p.parts) > 1:
            continue
        shutil.copyfile(HERE / p, work / p)
    for part in ('quota', 'composition'):
        with zipfile.ZipFile(work / (part + '.zip')) as z:
            check_archive(z)
            if part == 'quota':
                lock_count += check_lock(z, 'holdout/raw/out/lock.json', 'digest', 'holdout/raw/')
                lock_count += check_lock(z, 'holdout/run_lock.json', 'hashes', 'holdout/')
            else:
                lock_count += check_lock(z, 'analysis_lock.json', 'hashes')
                lock_count += check_lock(z, 'initial/analysis_lock.json', 'hashes',
                                         'initial/', fallback=True)
            z.extractall(work / part)
    print(f'PASS  Source checksums, both nested manifests and {lock_count} local lock entries')


def compare(name, saved, rebuilt):
    if saved == rebuilt:
        return 0.0
    def rows(data):
        return [line for line in csv.reader(io.StringIO(data.decode('utf-8-sig'))) if line]
    a, b = rows(saved), rows(rebuilt)
    expect(len(a) == len(b), f'{name} row count differs')
    largest = 0.0
    for i, (row1, row2) in enumerate(zip(a, b), 1):
        expect(len(row1) == len(row2), f'{name} row {i} changed column count')
        for j, (x, y) in enumerate(zip(row1, row2), 1):
            if x == y:
                continue
            where = f'{name} row {i} field {j} differs ({x!r}, {y!r})'
            try:
                old, new = float(x), float(y)
            except ValueError:
                raise ValueError(where) from None
            expect(math.isclose(old, new, rel_tol=1e-9, abs_tol=1e-8), where)
            largest = max(largest, abs(old - new))
    return largest


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path,
                        help='Create a new directory for logs and regenerated tables.')
    parser.add_argument('--check-only', action='store_true',
                        help='Check release manifests and study plan records, then stop.')
    args = parser.parse_args()
    if not __debug__:
        parser.error('Use standard Python without the -O or -OO flag.')
    if sys.version_info < (3, 11):
        parser.error('Python 3.11 or later is required.')
    if args.output and args.output.exists():
        parser.error('Choose a new output directory to keep existing files intact.')
    with tempfile.TemporaryDirectory(prefix='quota_check_') as temp:
        work = Path(temp)
        prepare(work)
        if args.check_only:
            return
        import numpy
        import pandas
        print(f'Python {sys.version.split()[0]}, NumPy {numpy.__version__}, pandas {pandas.__version__}')
        saved = {p: (work / p).read_bytes() for p in CSV_PATHS}
        # Mark baseline files so a skipped write cannot pass the file comparison.
        for p in CSV_PATHS:
            os.utime(work / p, (946684800, 946684800))
        logs = {}
        env = os.environ.copy()
        env.update(PYTHONIOENCODING='utf-8', OPENBLAS_NUM_THREADS='1',
                   OMP_NUM_THREADS='1', MKL_NUM_THREADS='1')
        env.pop('PYTHONOPTIMIZE', None)
        for folder, scripts in RUNS:
            for stem in scripts.split():
                name = stem + '.py'
                proc = subprocess.run([sys.executable, '-B', name], cwd=work / folder,
                                      env=env, capture_output=True)
                if proc.returncode:
                    sys.stderr.write((proc.stdout + proc.stderr).decode('utf-8', 'replace'))
                    raise RuntimeError(f'{folder}/{name} failed')
                logs[stem] = proc.stdout + proc.stderr
                print('PASS ', (Path(folder) / name).as_posix(), flush=True)
        maximum = 0.0
        for p in CSV_PATHS:
            expect((work / p).stat().st_mtime > 946684802, f'{p} was not regenerated')
            maximum = max(maximum, compare(p, saved[p], (work / p).read_bytes()))
        print(f'PASS  {len(logs)} analysis entry points and {len(saved)} regenerated CSV files')
        print(f'Largest absolute numeric difference: {maximum:.3g}')
        if args.output:
            args.output.mkdir(parents=True)
            for p in CSV_PATHS:
                (args.output / p).parent.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(work / p, args.output / p)
            (args.output / 'logs').mkdir()
            for key, value in logs.items():
                (args.output / 'logs' / (key + '.txt')).write_bytes(value)
            print('Regenerated tables and logs saved to', args.output)


if __name__ == '__main__':
    main()

