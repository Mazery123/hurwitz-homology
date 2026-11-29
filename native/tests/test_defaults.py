"""Automatic run directories, coefficient separation, resume and resource settings."""
from pathlib import Path
import csv
import shutil
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]

def run(cwd, binary, family, size, k, n, extra=()):
    command = [str(ROOT/'build'/binary), '--group', family,
               '--d' if family == 'symmetric' else '--m', str(size),
               '--k', str(k), '--n', str(n), '--no-combined', *extra]
    result = subprocess.run(command, cwd=cwd, text=True, capture_output=True, timeout=60)
    assert result.returncode == 0, result.stdout + result.stderr
    return result.stdout

with tempfile.TemporaryDirectory(prefix='hurwitz-defaults-') as tmp:
    tmp = Path(tmp)
    cases = [
        ('hurwitz-fp31','symmetric',3,1,[],'S3_F31_k1'),
        ('hurwitz-q','symmetric',3,1,[],'S3_Q_k1'),
        ('hurwitz-fp','symmetric',3,1,['--prime','101'],'S3_F101_k1'),
        ('hurwitz-fp','symmetric',3,1,[],'S3_F2147483647_k1'),
        ('hurwitz-fp31','dihedral',3,1,[],'D3_F31_k1'),
        ('hurwitz-fp31','symmetric',3,2,[],'S3_F31_k2'),
    ]
    for binary,family,size,k,flags,directory in cases:
        output = run(tmp,binary,family,size,k,4,flags)
        target = tmp/'runs'/directory
        assert target.is_dir(), (target,output)
        assert list(target.glob('component_*/state*.bin'))
        assert f'checkpoint_dir={target}' in output
        assert 'max_threads=6' in output and 'memory_budget_GiB=12.0' in output
    print('PASS default paths distinguish groups, cutoffs, Q, F31 and arbitrary primes', flush=True)

    # Generic and packed F31 builds identify the same mathematical run.
    output = run(tmp,'hurwitz-fp','symmetric',3,1,5,
                 ['--prime','31','--threads','2','--memory-gb','1.5'])
    assert 'completed_through=4' in output
    assert 'max_threads=2' in output and 'memory_budget_GiB=1.5' in output
    assert f'checkpoint_dir={tmp/"runs/S3_F31_k1"}' in output
    output = run(tmp,'hurwitz-fp31','symmetric',3,1,6)
    assert 'completed_through=5' in output
    path = tmp/'runs/S3_F31_k1/results_S3_k1_p31_both/betti.csv'
    with path.open() as stream:
        rows = list(csv.DictReader(stream))
    assert rows[-1]['n'] == '6' and rows[-1]['whole_b1'] == '11'
    alias = run(tmp,'hurwitz-q','symmetric',3,1,5,['--workers','3','--memory-gb','2'])
    assert 'completed_through=4' in alias
    assert 'max_threads=3' in alias and 'memory_budget_GiB=2.0' in alias
    assert f'checkpoint_dir={tmp/"runs/S3_Q_k1"}' in alias
    print('PASS automatic resume, F31 cross-build compatibility, --workers alias and resource overrides', flush=True)

    # Explicit paths retain previous behavior and can point at older run directories.
    manual = tmp/'older checkpoint folder'
    shutil.copytree(tmp/'runs/S3_F31_k1',manual)
    output = run(tmp,'hurwitz-fp31','symmetric',3,1,7,['--checkpoint-dir',str(manual)])
    assert 'completed_through=6' in output and f'checkpoint_dir={manual}' in output
    assert list(manual.glob('component_3_k1_p31/state*.bin'))
    # The automatically selected run was not advanced by the manual override.
    with path.open() as stream:
        assert list(csv.DictReader(stream))[-1]['n'] == '6'
    invalid = subprocess.run([str(ROOT/'build/hurwitz-fp31'),'--checkpoint-dir',''],
                             cwd=tmp,text=True,capture_output=True,timeout=10)
    assert invalid.returncode != 0 and '--checkpoint-dir must not be empty' in invalid.stderr
    print('PASS explicit old-directory overrides and invalid empty paths', flush=True)
print('All default-path and resource-setting checks passed.', flush=True)
