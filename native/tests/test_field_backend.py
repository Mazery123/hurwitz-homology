"""Exact fast tables, legacy selection, endpoint counts and shared prefixes."""
import csv
import os
from pathlib import Path
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]
ENV = dict(os.environ)
for key in ('HUR_THREAD_BUDGET', 'HUR_CERT_WORKERS'):
    ENV.pop(key, None)


def run(directory, name='S3', k=3, n=6, backend='fast', exe='hurwitz-fp31', extra=(), allowed=(0,)):
    args = [str(ROOT/'build'/exe), '--instance', name, '--k', str(k), '--n', str(n),
            '--backend', backend, '--workers', '3', '--memory-gb', '3',
            '--checkpoint-dir', str(directory), '--no-combined', *extra]
    p = subprocess.run(args, cwd=ROOT, env=ENV, text=True, stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT, timeout=180)
    assert p.returncode in allowed, (args, p.stdout[-5000:])
    if p.returncode:
        return p
    return list(csv.DictReader(next(directory.glob('results_*/betti.csv')).open())), p.stdout


with tempfile.TemporaryDirectory(prefix='hurwitz-field-backends-') as temp:
    temp = Path(temp)
    for name, k, n in [('S3', 5, 8), ('S4', 3, 5), ('S5', 2, 5),
                       ('D5', 3, 6), ('A4_3A', 3, 5), ('Aff9_Ti', 2, 4),
                       ('SL2_5_U', 2, 3)]:
        fast, log = run(temp/(name+'_fast'), name, k, n)
        legacy, _ = run(temp/(name+'_legacy'), name, k, n, backend='legacy')
        assert fast == legacy, name
        assert 'backend=fast' in log
        print('PASS fast/legacy exact whole/full tables:', name, flush=True)

    # General primes use the same engine without the F31-only chain reductions.
    for name in ('S3', 'D5', 'A4_3A'):
        fast, _ = run(temp/(name+'_101fast'), name, 2, 4, exe='hurwitz-fp', extra=['--prime', '101'])
        old, _ = run(temp/(name+'_101old'), name, 2, 4, exe='hurwitz-fp', backend='legacy', extra=['--prime', '101'])
        assert fast == old
    for prime in (2, 3):
        auto, log = run(temp/f'p{prime}_auto', exe='hurwitz-fp', backend='auto', extra=['--prime', str(prime)])
        old, _ = run(temp/f'p{prime}_old', exe='hurwitz-fp', backend='legacy', extra=['--prime', str(prime)])
        assert auto == old and 'BACKEND legacy' in log
        # Catalog actions use a verified prime-to-p subgroup at small primes.
        fast, _ = run(temp/f'catalog_p{prime}_fast', name='A4_3A', k=2, n=4,
                      exe='hurwitz-fp', extra=['--prime', str(prime), '--verify-symmetry'])
        old, _ = run(temp/f'catalog_p{prime}_old', name='A4_3A', k=2, n=4,
                     exe='hurwitz-fp', backend='legacy', extra=['--prime', str(prime)])
        assert fast == old

    # A previous native basis is resumed instead of silently being discarded.
    old_dir = temp/'old_resume'
    run(old_dir, n=4, backend='legacy')
    actual, log = run(old_dir, n=6, backend='auto')
    reference, _ = run(temp/'old_reference', backend='legacy')
    assert actual == reference and 'completed_through=4' in log and 'BACKEND legacy' in log
    assert list(old_dir.glob('component_*/state.bin'))

    # New runs default to fast, including serial resume with the DP word path.
    fresh = temp/'new_resume'
    run(fresh, n=4, backend='auto')
    actual, log = run(fresh, n=6, backend='auto', extra=['--workers', '1', '--word-cache-mb', '0'])
    reference, _ = run(temp/'new_reference')
    assert actual == reference and 'backend=fast' in log and 'completed_through=4' in log
    states = list(fresh.glob('component_*/state_symmetry.bin')); assert states
    for path in states:
        assert path.read_bytes() == (temp/'new_reference'/path.relative_to(fresh)).read_bytes()

    kept = temp/'kept_orbits'
    run(kept, n=4, extra=['--keep-sectors'])
    assert list(kept.glob('component_*/orbit_work/n4/orbit_*.bin'))
    assert not list(fresh.glob('component_*/orbit_work/n*/orbit_*.bin'))

    # Final-only counts still include ALL degrees, exact even when positive.
    endpoint = temp/'endpoint'
    counts, _ = run(endpoint, extra=['--final-counts-only'])
    assert counts == reference
    again, log = run(endpoint, extra=['--final-counts-only'])
    assert again == counts and 'completed_through=6' in log and 'N_BEGIN' not in log
    actual, _ = run(endpoint, n=7)
    reference7, _ = run(temp/'reference7', n=7)
    assert actual == reference7
    for path in endpoint.glob('component_*/state_symmetry.bin'):
        assert path.read_bytes() == (temp/'reference7'/path.relative_to(endpoint)).read_bytes()

    # Per-sector final-count caches are checksummed too.
    corrupt = temp/'corrupt_endpoint'
    run(corrupt, extra=['--final-counts-only'])
    for path in corrupt.rglob('equivariant_final_n*.scalar'):
        path.unlink()
    path = next(corrupt.rglob('*.counts')); data = bytearray(path.read_bytes()); data[-1] ^= 1; path.write_bytes(data)
    error = run(corrupt, extra=['--final-counts-only'], allowed=(1,))
    assert 'checksum' in error.stdout

    # The exact table and zero-search drivers share an uncapped source prefix.
    shared = temp/'shared'
    run(shared, k=4, n=8)
    p = subprocess.run([str(ROOT/'build/hurwitz-zero'), '--instance', 'S3', '--k', '4',
                        '--n', '9', '--zero-start', '9', '--workers', '3', '--memory-gb', '3',
                        '--no-combined', '--checkpoint-dir', str(shared)], cwd=ROOT, env=ENV,
                       text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=180)
    assert p.returncode in (0, 2), p.stdout[-5000:]
    assert 'ZERO_PREFIX completed=1 ' not in p.stdout
    actual, log = run(shared, k=4, n=10)
    reference, _ = run(temp/'shared_reference', k=4, n=10)
    assert actual == reference and 'completed_through=9' in log
    print('PASS prime fallback, legacy resume, fast resume, exact endpoint caching/corruption, and shared zero/table prefixes', flush=True)
