"""Whole/full CSV views: values, bounds, cutoffs, locking, import and recovery."""
import csv
import fcntl
from pathlib import Path
import subprocess
import tempfile
import time

ROOT = Path(__file__).resolve().parents[1]
MERGE = ROOT/'build/hurwitz-merge'


def execute(command, ok=True):
    result = subprocess.run([str(x) for x in command], text=True, capture_output=True, timeout=120)
    assert (result.returncode == 0) == ok, result.stdout + result.stderr
    return result


def table(path):
    with path.open(newline='') as stream:
        return {int(row['n']): row for row in csv.DictReader(stream)}


def view(directory, group, locus='whole'):
    return table(directory/f'{group}_{locus}.csv')


def snapshots(directory, group):
    return [(directory/f'{group}_{suffix}.csv').read_bytes() for suffix in ('whole','full','records')]


def ledger(path):
    with path.open(newline='') as stream:
        return list(csv.DictReader(stream))


def solver(binary, group, size, k, n, directory, shared, extra=()):
    return [ROOT/'build'/binary, '--group', group,
            '--d' if group == 'symmetric' else '--m', str(size),
            '--k', str(k), '--n', str(n), '--threads', '2', '--memory-gb', '5',
            '--progress', 'quiet', '--checkpoint-dir', directory,
            '--combined-dir', shared, *extra]


def report(path, field, value, status=None):
    """Synthetic fixtures test merge rules, not Hurwitz computations."""
    with path.open('w', newline='') as stream:
        writer = csv.writer(stream)
        writer.writerow(['n', 'coefficient_field', 'whole_b0', 'rational_status'])
        writer.writerow([1, field, value, status or ('rationally_certified' if field == 'Q' else 'finite_field_upper_bounds')])


with tempfile.TemporaryDirectory(prefix='hurwitz-combined-') as tmp:
    tmp = Path(tmp)
    shared, runs = tmp/'combined', tmp/'runs'
    fp = solver('hurwitz-fp31', 'symmetric', 3, 2, 5, runs/'S3_F31_k2', shared)
    execute(fp)
    whole = view(shared,'S3')
    assert list(whole[5]) == ['n','b0','b1','b2']
    assert whole[5]['b2'] == '<=12 (31)'
    assert whole[1]['b2'] == '0'  # field bound zero certifies rational zero
    assert list(view(shared,'S3','full')[5]) == list(whole[5])
    assert not (shared/'S3.csv').exists()

    execute(solver('hurwitz-q', 'symmetric', 3, 3, 6, runs/'S3_Q_k3', shared))
    whole = view(shared,'S3')
    assert whole[5]['b2'] == '12'  # exact Q replaces a displayed field bound
    assert whole[6]['b3'] == '17' and whole[1]['b3'] == '0'
    execute(solver('hurwitz-fp', 'symmetric', 3, 0, 7, runs/'S3_F3_k0', shared, ['--prime','3']))
    whole = view(shared,'S3')
    assert whole[6]['b3'] == '17' and whole[7]['b3'] == ''
    assert whole[5]['b0'] == '6' and whole[7]['b0'] == '<=6 (3)'
    records = ledger(shared/'S3_records.csv')
    assert len({(r['n'],r['degree'],r['space'],r['coefficient_field']) for r in records}) == len(records)
    assert {r['coefficient_field'] for r in records if (r['n'],r['degree'],r['space']) == ('5','0','whole')} == {'Q','p3','p31'}

    copied = tmp/'backfill'
    resume = list(fp)
    resume[resume.index('--combined-dir')+1] = copied
    execute(resume)
    assert view(copied,'S3')[5]['b2'] == '<=12 (31)'
    before = snapshots(shared,'S3')
    execute(fp)
    assert snapshots(shared,'S3') == before
    print('PASS separate whole/full CSVs, exact Q priority, zero bounds, blanks, cross-k retention and resumed backfill', flush=True)

    commands = [
        solver('hurwitz-q','symmetric',4,0,5,runs/'S4_Q_k0',shared),
        solver('hurwitz-fp31','symmetric',4,1,5,runs/'S4_F31_k1',shared),
        solver('hurwitz-fp','symmetric',4,2,5,runs/'S4_F101_k2',shared,['--prime','101']),
        solver('hurwitz-fp31','dihedral',4,1,5,runs/'D4_F31_k1',shared),
    ]
    processes = [subprocess.Popen([str(x) for x in c], text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE) for c in commands]
    for process in processes:
        stdout, stderr = process.communicate(timeout=120)
        assert process.returncode == 0, stdout + stderr
    assert (shared/'S4_whole.csv').exists() and (shared/'D4_whole.csv').exists()
    s4 = view(shared,'S4')
    assert s4[5]['b0'] == '42'
    assert s4[5]['b1'] == '<=126 (31)' and s4[5]['b2'] == '<=216 (101)'
    with (shared/'.S3.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        waiting = subprocess.Popen([str(x) for x in fp], text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        time.sleep(0.2)
        assert waiting.poll() is None
        fcntl.flock(lock, fcntl.LOCK_UN)
    stdout, stderr = waiting.communicate(timeout=60)
    assert waiting.returncode == 0, stdout + stderr
    print('PASS concurrent updates, independent S4/D4 outputs and lock waiting', flush=True)

    imported = tmp/'imported'
    execute([MERGE, '--scan', runs, '--combined-dir', imported])
    for group in ('S3','S4','D4'):
        for locus in ('whole','full'):
            assert (shared/f'{group}_{locus}.csv').read_bytes() == (imported/f'{group}_{locus}.csv').read_bytes()
    saved = snapshots(imported,'S3')
    (imported/'S3_whole.csv').unlink()
    (imported/'S3_full.csv').unlink()
    # Simulate an old aggregate CSV next to its unchanged record ledger.
    (imported/'S3.csv').write_text('n,whole_b0_Q,whole_b0_upper,whole_b0_upper_primes\n1,,3,31\n')
    execute([MERGE, '--rebuild', '--combined-dir', imported])
    assert snapshots(imported,'S3') == saved
    old = tmp/'legacy,with"quotes.csv'
    report(old, 'p31', 5)
    execute([MERGE,'--csv',old,'--group','dihedral','--m','5','--combined-dir',imported])
    assert view(imported,'D5')[1]['b0'] == '<=5 (31)'
    assert ledger(imported/'D5_records.csv')[0]['source_csv'] == str(old)
    print('PASS report import, old-ledger migration to new views, recovery and quoted source paths', flush=True)

    fixtures = tmp/'fixtures'; fixtures.mkdir()
    f31, f101, f103, q = [fixtures/(name+'.csv') for name in ('f31','f101','f103','q')]
    report(f31,'p31',7); report(f101,'p101',7); report(f103,'p103',6); report(q,'Q',5)
    base = [MERGE,'--group','symmetric','--d','8','--combined-dir',imported]
    execute([*base,'--csv',f31,'--csv',f101])
    # A positive agreement at primes stays an upper bound; the smallest tied prime is shown.
    assert view(imported,'S8')[1]['b0'] == '<=7 (31)'
    execute([*base,'--csv',f103])
    assert view(imported,'S8')[1]['b0'] == '<=6 (103)'
    execute([*base,'--csv',q])
    assert view(imported,'S8')[1]['b0'] == '5'
    assert view(imported,'S8','full')[1]['b0'] == ''
    assert len(ledger(imported/'S8_records.csv')) == 4

    snapshot = snapshots(imported,'S8')
    report(f31,'p31',8)
    failed = execute([*base,'--csv',f31],ok=False)
    assert 'conflicting Betti values' in failed.stderr
    bad = fixtures/'bad.csv'; report(bad,'p107',4)
    failed = execute([*base,'--csv',bad],ok=False)
    assert 'rational value exceeds finite-field bound' in failed.stderr
    assert snapshots(imported,'S8') == snapshot
    report(bad,'p107',6,status='uncertified')
    assert 'uncertified' in execute([*base,'--csv',bad],ok=False).stderr
    report(bad,'p107','-1')
    assert 'nonnegative Betti' in execute([*base,'--csv',bad],ok=False).stderr
    print('PASS best-bound formatting, tied-prime choice, exact-value replacement and conflict rollback', flush=True)

    huge = 123456789012345678901234567890
    report(q,'Q',huge); report(f101,'p101',huge+1)
    large = [MERGE,'--group','dihedral','--m','9','--combined-dir',imported]
    execute([*large,'--csv',f101])
    assert view(imported,'D9')[1]['b0'] == f'<={huge+1} (101)'
    execute([*large,'--csv',q])
    assert view(imported,'D9')[1]['b0'] == str(huge)
    assert not list(imported.glob('*.tmp'))
    split = tmp/'split-loci'
    execute([*solver('hurwitz-fp31','dihedral',3,1,5,runs/'D3_full',split),'--space','full'])
    assert view(split,'D3')[5]['b0'] == '' and view(split,'D3','full')[5]['b0'] != ''
    execute([*solver('hurwitz-q','dihedral',3,0,3,runs/'D3_whole',split),'--space','whole'])
    assert view(split,'D3')[3]['b0'] == '6' and view(split,'D3','full')[3]['b0'] == '<=3 (31)'
    assert view(split,'D3')[5]['b0'] == '' and view(split,'D3','full')[5]['b0'] != ''
    assert list(view(split,'D3')[5]) == list(view(split,'D3','full')[5])
    default_cwd = tmp/'default-directory'; default_cwd.mkdir()
    automatic = solver('hurwitz-fp31','symmetric',3,0,3,runs/'S3_default',shared)
    i = automatic.index('--combined-dir'); del automatic[i:i+2]
    result = subprocess.run([str(x) for x in automatic],cwd=default_cwd,text=True,capture_output=True,timeout=60)
    assert result.returncode == 0, result.stdout + result.stderr
    assert (default_cwd/'combined-results/S3_whole.csv').exists()
    assert (default_cwd/'combined-results/S3_full.csv').exists()
    print('PASS whole/full axis alignment and automatic default-directory updates', flush=True)
    disabled = tmp/'disabled'
    execute([*solver('hurwitz-fp31','dihedral',3,0,3,runs/'D3_disabled',disabled),'--no-combined'])
    assert not disabled.exists()
    print('PASS arbitrary-precision values/bounds and --no-combined', flush=True)
print('All combined CSV checks passed.', flush=True)
