"""Real-process partial pivot resume, entry guards and corruption checks."""
import json
import os
from pathlib import Path
import shutil
import signal
import subprocess
import time
import tempfile
import atexit

ROOT = Path(__file__).resolve().parents[1]
BASE = Path(tempfile.mkdtemp(prefix='hurwitz-panel-test-'))
atexit.register(shutil.rmtree, BASE, ignore_errors=True)
env = dict(os.environ, HUR_PARTIAL_MIN_ENTRIES='0')
for key in ('HUR_THREAD_BUDGET', 'HUR_CERT_WORKERS'):
    env.pop(key, None)

def command(name, *extra):
    return [str(ROOT/'build/hurwitz-zero'), '--group', 'symmetric', '--d', '3',
            '--k', '5', '--zero-target', '21', '--workers', '3', '--memory-gb', '4',
            '--no-combined', '--checkpoint-dir', str(BASE/name), *extra]

def run(name, *extra, eager=False, expect=0):
    local = dict(env)
    if eager:
        local['HUR_F31_EAGER'] = '1'
    p = subprocess.run(command(name, *extra), env=local, cwd=ROOT,
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                       text=True, timeout=180)
    (BASE/(name+'.log')).write_text(p.stdout)
    assert p.returncode == expect, p.stdout[-4000:]
    return p.stdout

reference = run('reference', '--sector-checkpoint-seconds', '0', eager=True)
assert 'CERTIFIED_ZERO' in reference
p = subprocess.Popen(command('resumed', '--sector-checkpoint-seconds', '0.005'),
                     env=env, cwd=ROOT, stdout=subprocess.PIPE,
                     stderr=subprocess.STDOUT, text=True, bufsize=1)
lines = []
sent = False
for line in p.stdout:
    lines.append(line)
    if ('PARTIAL_SAVED' in line and 'complete=0' in line and
            'panel_rows=0 ' not in line and not sent):
        p.send_signal(signal.SIGINT)
        sent = True
code = p.wait(timeout=30)
(BASE/'interrupted.log').write_text(''.join(lines))
assert sent and code != 0, (sent, code)
snapshots = list((BASE/'resumed').rglob('*.panels'))
assert snapshots, 'no partial snapshot was retained'
# Damage a copy, check that it is refused, then restore the exact bytes.
snapshot = max(snapshots, key=lambda path: path.stat().st_mtime_ns)
original = snapshot.read_bytes()
damaged = bytearray(original)
damaged[-1] ^= 1
snapshot.write_bytes(damaged)
bad = run('resumed', '--sector-checkpoint-seconds', '0.005', expect=1)
assert 'checksum mismatch' in bad, bad[-4000:]
snapshot.write_bytes(original)
resumed = run('resumed', '--sector-checkpoint-seconds', '0.005')
assert 'PARTIAL_RESUMED' in resumed and 'CERTIFIED_ZERO' in resumed

def source_files(name):
    return {str(p.relative_to(BASE/name)): p.read_bytes()
            for p in (BASE/name).rglob('state_symmetry.bin')}

assert source_files('reference') == source_files('resumed'), 'source checkpoint bytes differ'
guarded = run('limited', '--pivot-limit', '100', '--sector-checkpoint-seconds', '0.005', expect=1)
assert 'pivot storage limit reached:' in guarded and '--pivot-limit auto' in guarded
unlimited = run('limited', '--pivot-limit', 'auto', '--sector-checkpoint-seconds', '0.005')
assert 'CERTIFIED_ZERO' in unlimited
assert source_files('reference') == source_files('limited')
for value in ('-1', 'bogus', '1.5'):
    rejected = run('invalid', '--pivot-limit', value, expect=1)
    assert '--pivot-limit requires' in rejected
summary = {'interrupted_in_initial_panel': True, 'checksum_damage_rejected': True,
           'resumed_source_checkpoint_bytes_match_eager': True,
           'explicit_cap_and_auto_resume': True}
(BASE/'results.json').write_text(json.dumps(summary, indent=2)+'\n')
print('PASS partial initial-panel interruption/resume, corrupt snapshot, byte-identical eager/parallel sources, explicit/auto pivot guards')
