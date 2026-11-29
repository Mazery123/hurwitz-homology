"""Independent braid-orbit/bar comparisons for every workbook instance."""
import csv
from functools import lru_cache
from itertools import product
import json
import os
from pathlib import Path
import signal
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]
ENV = dict(os.environ)
for key in ('HUR_THREAD_BUDGET', 'HUR_CERT_WORKERS'):
    ENV.pop(key, None)


def run(exe, name, k, n, directory, extra=(), allowed=(0,)):
    args = [str(ROOT/'build'/exe), '--instance', name, '--k', str(k),
            '--n', str(n), '--workers', '3', '--memory-gb', '3', '--no-combined',
            '--progress', 'quiet', '--checkpoint-dir', str(directory), *extra]
    p = subprocess.run(args, cwd=ROOT, env=ENV, text=True,
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=180)
    assert p.returncode in allowed, (args, p.stdout[-5000:])
    if exe.startswith('hurwitz-zero'):
        return p, list(csv.DictReader((directory/f'target_n{n}_cap{n-k}'/'finite_field_values.csv').open()))
    return list(csv.DictReader(next(directory.glob('results_*/betti.csv')).open()))


def oracle(g):
    size = g['order']; letters = g['letters']; table = g['table']; rack = g['rack']

    @lru_cache(None)
    def generates(values):
        gens = [letters[a] for a in values]
        seen = {0}; queue = [0]
        for x in queue:
            for a in gens:
                y = table[x*size+a]
                if y not in seen:
                    seen.add(y); queue.append(y)
        return len(seen) == size

    def full(w):
        return generates(tuple(sorted(set(w))))

    def orbits(n):
        q = len(letters); parent = list(range(q**n))

        def root(a):
            while a != parent[a]:
                parent[a] = parent[parent[a]]; a = parent[a]
            return a

        def code(w):
            value = 0
            for a in w:
                value = value*q+a
            return value

        for w in product(range(q), repeat=n):
            a = root(code(w))
            for j in range(n-1):
                v = w[:j]+(w[j+1], rack[w[j+1]][w[j]])+w[j+2:]
                b = root(code(v))
                if a != b:
                    parent[b] = a
        representatives = [i for i in range(len(parent)) if root(i) == i]
        full_count = 0
        for i in representatives:
            w = []
            for _ in range(n):
                w.append(i % q); i //= q
            full_count += full(tuple(reversed(w)))
        return len(representatives), full_count

    @lru_cache(None)
    def shuffle(a, b):
        if not a:
            return {b: 1}
        if not b:
            return {a: 1}
        out = {}
        for w, value in shuffle(a[1:], b).items():
            v = (a[0],)+w; out[v] = out.get(v, 0)+value
        acted = tuple(rack[b[0]][x] for x in a)
        for w, value in shuffle(acted, b[1:]).items():
            v = (b[0],)+w; out[v] = out.get(v, 0)+(-1)**len(a)*value
        return {w: value for w, value in out.items() if value}

    def rank(matrix):
        # Sparse Gaussian elimination independent of the C++ solver.
        pivots = {}
        for row in matrix:
            row = {j: value % 31 for j, value in enumerate(row) if value % 31}
            while row:
                j = min(row); value = row[j]
                if j not in pivots:
                    inv = pow(value, -1, 31)
                    pivots[j] = {k: v*inv % 31 for k, v in row.items()}
                    break
                for k, v in pivots[j].items():
                    new = (row.get(k, 0)-value*v) % 31
                    if new:
                        row[k] = new
                    else:
                        row.pop(k, None)
        return len(pivots)

    def bar3(only_full):
        sectors = {}
        for w in product(range(len(letters)), repeat=3):
            if only_full and not full(w):
                continue
            s = 0
            for a in w:
                s = table[s*size+letters[a]]
            sectors.setdefault(s, []).append(w)
        answer = [0, 0, 0]
        for words in sectors.values():
            count = len(words); index = {w: i for i, w in enumerate(words)}
            d2 = [[0]*(2*count) for _ in words]
            d3 = [[0]*count for _ in range(2*count)]
            for j, w in enumerate(words):
                for v, c in shuffle(w[:1], w[1:]).items():
                    d2[index[v]][j] += c
                for v, c in shuffle(w[:2], w[2:]).items():
                    d2[index[v]][count+j] += c
                for v, c in shuffle(w[:1], w[1:2]).items():
                    d3[count+index[v+w[2:]]][j] += c
                for v, c in shuffle(w[1:2], w[2:]).items():
                    d3[index[w[:1]+v]][j] -= c
            r2, r3 = rank(d2), rank(d3)
            for k, value in enumerate((count-r3, 2*count-r2-r3, count-r2)):
                answer[k] += value
        return answer

    return orbits, bar3


with tempfile.TemporaryDirectory(prefix='hurwitz-catalog-') as temporary:
    temporary = Path(temporary); dump = temporary/'groups.json'
    subprocess.run([str(ROOT/'build/catalog-checks'), '--dump', str(dump)],
                   cwd=ROOT, env=ENV, check=True, timeout=180)
    groups = json.loads(dump.read_text())
    expected = {r['name'] for r in csv.DictReader((ROOT/'data/instances.csv').open())}
    listed = set(subprocess.check_output([str(ROOT/'build/hurwitz-fp31'), '--list-instances'], cwd=ROOT, env=ENV, text=True).split())
    assert listed == expected, (listed-expected, expected-listed)
    bar_cases = {'A4_3A', 'A5_2A', 'A5_3A', 'A5_5A', 'A5_5B', 'Aff5_T2',
                 'Aff7_T2', 'Aff8_Ta', 'Aff9_Ti', 'Aff9_T1i', 'GDih3x3',
                 'SL2_3_U', 'SL2_5_U', 'SL2_7_U'}
    for g in groups:
        name = g['name']; orbit, bar = oracle(g)
        values = [orbit(n) for n in (1, 2, 3)]
        rows = run('hurwitz-fp31', name, 0, 3, temporary/(name+'_H0'))
        assert [(int(r['whole_b0']), int(r['full_b0'])) for r in rows] == values, name
        rows = run('hurwitz-fp31', name, 1, 2, temporary/(name+'_H1'))
        assert (int(rows[1]['whole_b1']), int(rows[1]['full_b1'])) == values[1], name
        p, fields = run('hurwitz-zero', name, 0, 3, temporary/(name+'_zero'),
                        ['--zero-target', '3', '--zero-no-cache'], allowed=(0, 2))
        field = next(r for r in fields if r['space'] == 'full' and r['n'] == '3' and r['k'] == '0')
        assert int(field['value']) == values[2][1] and field['status'] == 'exact', name
        assert ('CERTIFIED_ZERO' in p.stdout) == (values[2][1] == 0), name
        if name in bar_cases:
            rows = run('hurwitz-fp31', name, 2, 3, temporary/(name+'_bar'))
            for scope in ('whole', 'full'):
                actual = [int(rows[-1][f'{scope}_b{k}']) for k in range(3)]
                assert actual == bar(scope == 'full'), (name, scope, actual)
        print('PASS', name, 'braid orbits, H1 at n=2, equivariant zero query'+(', direct whole/full bar H0..H2' if name in bar_cases else ''), flush=True)

    for name in ('A4_3A', 'Aff9_Ti', 'A5_3A', 'SL2_7_U', 'Aff31_T2'):
        # Exact Q at n=2 is independently known from the circle covers.
        g = next(g for g in groups if g['name'] == name)
        orbit, _ = oracle(g); values = orbit(2)
        rows = run('hurwitz-q', name, 1, 2, temporary/(name+'_Q'))
        assert tuple(int(rows[-1][f'{scope}_b{k}']) for k in (0, 1) for scope in ('whole', 'full')) == values*2

    for name in ('A4_3A', 'Aff9_Ti'):
        for exe in ('hurwitz-fp31', 'hurwitz-q'):
            resumed = temporary/(name+'_'+exe+'_resume'); fresh = temporary/(name+'_'+exe+'_fresh')
            run(exe, name, 2, 3, resumed)
            actual = run(exe, name, 2, 4, resumed, ['--workers', '1', '--word-cache-mb', '0'])
            reference = run(exe, name, 2, 4, fresh)
            assert actual == reference
            states = list(resumed.glob('component_*/state*.bin'))
            assert states
            for path in states:
                assert path.read_bytes() == (fresh/path.relative_to(resumed)).read_bytes()
    print('PASS named-instance Q, serial/parallel continuation and dense/DP checkpoint identity', flush=True)
    logfile = temporary/'zero.log'
    run('hurwitz-zero', 'A4_3A', 0, 3, temporary/'zero_log',
        ['--zero-target', '3', '--log-file', str(logfile)], allowed=(0, 2))
    assert 'ZERO_TEST' in logfile.read_text() and 'ZERO_PREFIX' in logfile.read_text()
    print('PASS certified-zero diagnostic log in quiet mode', flush=True)
