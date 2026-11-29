"""End-to-end checks against previous exact data and independent braid orbits."""
import csv
import json
from pathlib import Path
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]
EXPECTED_S3 = [
    [3,0,0,0,0,0,0], [5,5,0,0,0,0,0], [6,9,3,0,0,0,0],
    [6,11,11,6,0,0,0], [6,12,12,15,9,0,0], [6,11,10,17,41,29,0],
    [6,9,6,12,33,72,48], [6,7,1,5,21,75,167], [6,6,0,3,9,30,120],
]
EXPECTED_S4 = [
    [6,0,0,0,0,0], [17,17,0,0,0,0], [30,54,24,0,0,0],
    [38,95,132,75,0,0], [42,126,216,366,234,0], [45,135,242,531,1385,1006],
]


def run(binary, directory, d, n, k, extra=()):
    command = [str(ROOT/'build'/binary), '--d', str(d), '--n', str(n), '--k', str(k),
               '--no-combined', '--threads', '3', '--memory-gb', '5', '--checkpoint-dir', str(directory), *extra]
    result = subprocess.run(command, text=True, capture_output=True, timeout=180)
    if result.returncode:
        raise RuntimeError(result.stdout + result.stderr)
    prime = extra[list(extra).index('--prime')+1] if '--prime' in extra else '2147483647'
    fields = 'Q' if binary.endswith('-q') else 'p31' if binary.endswith('31') else 'p'+prime
    path = directory/f'results_S{d}_k{k}_{fields}_both'/'betti.csv'
    return list(csv.DictReader(path.open())), result.stdout


def check_expected(rows, expected, k):
    for row in rows:
        n = int(row['n'])
        actual = [int(row[f'whole_b{j}']) for j in range(k+1)]
        assert actual == expected[n-1][:k+1], (n,actual,expected[n-1])


def orbits(d, n):
    result = subprocess.run([str(ROOT/'build/orbits'),str(d),str(n)], text=True,
                            capture_output=True, check=True, timeout=60)
    return json.loads(result.stdout.splitlines()[-1])


with tempfile.TemporaryDirectory(prefix='hurwitz_sd_test_') as tmp:
    directory = Path(tmp)
    for binary in ['hurwitz-fp31','hurwitz-fp','hurwitz-q']:
        rows,_ = run(binary,directory/binary/'s3',3,9,6)
        check_expected(rows,EXPECTED_S3,6)
        rows,_ = run(binary,directory/binary/'s4',4,6,5)
        check_expected(rows,EXPECTED_S4,5)
        assert [int(rows[-1][f'full_b{k}']) for k in range(6)] == [12,58,151,397,1149,857]
        print(f'PASS {binary}: S3 through n=9,k=6; S4 through n=6,k=5',flush=True)
    for d,n in [(5,4),(6,5)]:
        independent = orbits(d,n)
        for binary in ['hurwitz-fp31','hurwitz-q']:
            rows,_ = run(binary,directory/binary/f's{d}',d,n,2)
            assert int(rows[-1]['whole_b0']) == independent['whole_b0']
            assert int(rows[-1]['full_b0']) == independent['full_b0']
        print(f'PASS S{d}: both coefficient modes match independent braid orbits at n={n}',flush=True)
    # Resume a larger target, change worker count and force the DP word path.
    resume = directory/'resume'
    run('hurwitz-fp31',resume,3,6,6)
    rows,log = run('hurwitz-fp31',resume,3,9,6,['--threads','1','--word-cache-mb','0'])
    check_expected(rows,EXPECTED_S3,6)
    assert 'completed_through=6' in log
    print('PASS checkpoint continuation and DP-only indexing',flush=True)
    endpoint=directory/'endpoint'
    rows,_=run('hurwitz-fp31',endpoint,3,9,6,['--final-counts-only'])
    check_expected(rows,EXPECTED_S3,6)
    rows,log=run('hurwitz-fp31',endpoint,3,9,6,['--final-counts-only'])
    assert 'completed_through=9' in log and 'START component=' not in log
    # The continuation prefix stops at n=8; asking for n=10 rebuilds n=9 maps.
    rows,_=run('hurwitz-fp31',endpoint,3,10,6)
    check_expected(rows[:9],EXPECTED_S3,6)
    assert [int(rows[-1][f'whole_b{k}']) for k in [4,5,6]]==[10,16,43]
    for binary in ['hurwitz-fp31','hurwitz-q']:
        rows,_=run(binary,directory/binary/'endpoint_s4',4,6,2,['--final-counts-only'])
        check_expected(rows,[row[:3] for row in EXPECTED_S4],2)
    print('PASS final counts, cached scalar resume, continuation after final counts, and arbitrary-strip rank-only mode',flush=True)
    # Integer partition inversion must also work in small characteristic.
    small = directory/'small_prime'
    run('hurwitz-fp',small,4,5,3,['--prime','3'])
    prime_csv = small/'results_S4_k3_p3_both'/'betti.csv'
    assert prime_csv.exists()
    # Corruption is detected even when only existing results are requested.
    checkpoint = next(resume.glob('component_3_*/state*.bin'))
    data=bytearray(checkpoint.read_bytes());data[len(data)//2]^=1;checkpoint.write_bytes(data)
    failed=subprocess.run([str(ROOT/'build/hurwitz-fp31'),'--d','3','--n','9','--k','6',
                           '--checkpoint-dir',str(resume)],text=True,capture_output=True)
    assert failed.returncode != 0 and 'checksum' in failed.stderr
    print('PASS small-prime inversion and checkpoint corruption detection',flush=True)
    # A narrow S5 strip exercises adaptive sparse verification beyond the
    # initial low-weight range.
    expected_full_s5 = [
        [0,0,0], [0,0,0], [0,0,0], [24,48,72], [50,150,350],
        [59,247,719], [60,280,800], [60,235,531],
    ]
    for binary in ['hurwitz-fp31','hurwitz-q']:
        rows,_ = run(binary,directory/binary/'s5_narrow',5,8,2)
        assert [[int(row[f'full_b{k}']) for k in range(3)] for row in rows] == expected_full_s5
    print('PASS S5 narrow strip through n=8 in both modes',flush=True)
print('All solver checks passed.',flush=True)
