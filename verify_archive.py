from pathlib import Path
import csv, hashlib, collections
root = Path(__file__).resolve().parent
exp = root / 'Step4_Experiments'
def check(path, expected, groups, keys, budget=None):
    with path.open(newline='', encoding='utf-8-sig') as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == expected, (path, len(rows))
    assert len({tuple(r[k] for k in keys) for r in rows}) == expected, path
    coverage = collections.defaultdict(set)
    for r in rows:
        coverage[tuple(r[k] for k in keys if k != 'seed')].add(int(r['seed']))
    assert len(coverage) == groups and all(s == set(range(100,130)) for s in coverage.values()), path
    if budget is not None:
        assert all(int(r['evaluations']) == budget for r in rows), path
    print(f'{path.relative_to(root)}: {expected} records verified')
check(root/'Step2_Base_ABC/results/all_runs.csv',150,5,('function','seed'))
check(exp/'results/all_runs.csv',10800,360,('problem','algorithm','seed'),40000)
check(exp/'supplemental/results/iap_runs.csv',900,30,('problem','algorithm','seed'),40000)
check(exp/'results/sal_sensitivity.csv',540,18,('problem','W','delta','seed'),40000)
for line in (root/'SHA256SUMS.txt').read_text().splitlines():
    digest, name = line.split('  ',1)
    assert hashlib.sha256((root/name).read_bytes()).hexdigest() == digest, name
print('All archived file hashes verified.')
