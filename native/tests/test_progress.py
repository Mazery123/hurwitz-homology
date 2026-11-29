"""Exercise the real solver's heartbeat, log levels, and resumed n counter."""
from pathlib import Path
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]

with tempfile.TemporaryDirectory(prefix='hurwitz-progress-') as tmp:
    tmp = Path(tmp)
    command = [str(ROOT/'build/hurwitz-fp31'), '--group', 'symmetric', '--d', '4',
               '--no-combined', '--k', '2', '--n', '8', '--threads', '2', '--memory-gb', '5',
               '--progress-seconds', '0.001', '--checkpoint-dir', str(tmp/'run'),
               '--log-file', str(tmp/'detail.log')]
    result = subprocess.run(command, text=True, capture_output=True, timeout=90)
    assert result.returncode == 0, result.stdout + result.stderr
    assert 'N_BEGIN n=8/8' in result.stdout
    assert 'RESULT n=8/8' in result.stdout
    assert 'PROGRESS n=' in result.stdout
    assert 'sectors_saved=' in result.stdout and 'sector_jobs=' in result.stdout and 'internal_compute_threads=' in result.stdout and 'CPU=' in result.stdout
    assert 'phase=' in result.stdout and 'count=' in result.stdout
    assert 'RAM=' in result.stdout and 'weight_elapsed=' in result.stdout
    assert '\x1b' not in result.stdout
    assert 'word index:' in (tmp/'detail.log').read_text()
    assert 'word index:' not in result.stdout
    assert not list((tmp/'run').glob('component_*/sectors/*.done')), 'committed caches were not cleaned'
    resumed = subprocess.run(command, text=True, capture_output=True, timeout=30)
    assert resumed.returncode == 0, resumed.stderr
    assert 'completed_through=8' in resumed.stdout
    assert 'N_BEGIN' not in resumed.stdout
    quiet_command = command + ['--progress', 'quiet']
    quiet_command[quiet_command.index('--checkpoint-dir')+1] = str(tmp/'quiet')
    quiet = subprocess.run(quiet_command, text=True, capture_output=True, timeout=90)
    assert quiet.returncode == 0, quiet.stderr
    assert 'PROGRESS' not in quiet.stdout and 'N_BEGIN' not in quiet.stdout
    assert 'RESULT n=8/8' in quiet.stdout and 'SAVED ' in quiet.stdout
    verbose_command = command + ['--progress', 'verbose']
    verbose_command[verbose_command.index('--checkpoint-dir')+1] = str(tmp/'verbose')
    verbose = subprocess.run(verbose_command, text=True, capture_output=True, timeout=90)
    assert verbose.returncode == 0, verbose.stderr
    assert 'word index:' in verbose.stdout
    print('PASS compact/verbose/quiet progress, independent heartbeat, logs and resume', flush=True)
