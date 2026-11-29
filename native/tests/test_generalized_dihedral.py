"""Generalized-dihedral CLI checks against independent braid orbits and CRT."""
import csv
from itertools import product
import os
from pathlib import Path
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]
ENV = dict(os.environ)
for key in ('HUR_THREAD_BUDGET', 'HUR_CERT_WORKERS'):
    ENV.pop(key, None)


def solve(exe, name, k, n, directory):
    command = [str(ROOT/'build'/exe), '--instance', name, '--k', str(k),
               '--n', str(n), '--workers', '2', '--memory-gb', '3',
               '--no-combined', '--progress', 'quiet',
               '--checkpoint-dir', str(directory)]
    p = subprocess.run(command, cwd=ROOT, env=ENV, text=True,
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                       timeout=180)
    assert p.returncode == 0, (command, p.stdout[-5000:])
    return list(csv.DictReader(next(directory.glob('results_*/betti.csv')).open()))


def braid_orbits(moduli, n):
    # Independent coordinates, with no C++ multiplication or subgroup tables.
    labels = list(product(*(range(m) for m in moduli)))
    index = {v: i for i, v in enumerate(labels)}
    q = len(labels)
    action = [[index[tuple((2*y-x) % m for x, y, m in zip(a, b, moduli))]
               for a in labels] for b in labels]
    parent = list(range(q**n))

    def root(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    def code(word):
        out = 0
        for a in word:
            out = out*q+a
        return out

    for word in product(range(q), repeat=n):
        a = root(code(word))
        for j in range(n-1):
            image = word[:j]+(word[j+1], action[word[j+1]][word[j]])+word[j+2:]
            b = root(code(image))
            if a != b:
                parent[b] = a
    representatives = [i for i in range(q**n) if root(i) == i]
    full = 0
    for value in representatives:
        word = []
        for _ in range(n):
            word.append(labels[value % q])
            value //= q
        differences = [tuple((a-b) % m for a, b, m in zip(v, word[0], moduli))
                       for v in word[1:]]
        zero = (0,)*len(moduli)
        seen, queue = {zero}, [zero]
        for v in queue:
            for delta in differences:
                w = tuple((a+b) % m for a, b, m in zip(v, delta, moduli))
                if w not in seen:
                    seen.add(w)
                    queue.append(w)
        full += len(seen) == q
    return len(representatives), full


def bettis(rows, k):
    return [[int(row[f'{space}_b{h}']) for space in ('whole', 'full')
             for h in range(k+1)] for row in rows]


def main():
    with tempfile.TemporaryDirectory(prefix='gdih-validation-') as tmp:
        temporary = Path(tmp)
        requested = {'GDih5x7': (5, 7), 'GDih7x7': (7, 7),
                     'GDih3x5': (3, 5), 'GDih3x7': (3, 7)}
        cases = dict(requested, GDih3x9=(3, 9), GDih2x4=(2, 4),
                     GDih2x3=(2, 3), GDih9=(9,), GDih3x3x3=(3, 3, 3),
                     GDih3x3x5=(3, 3, 5))
        listed = set(subprocess.check_output(
            [str(ROOT/'build/hurwitz-fp31'), '--list-instances'], text=True).split())
        expected = {r['name'] for r in csv.DictReader((ROOT/'data/instances.csv').open())}
        assert listed == expected and set(requested) <= listed
        print('PASS catalog lists all four requested instances', flush=True)
        for name, moduli in cases.items():
            last = 2 if name == 'GDih3x3x5' else 3
            expected = [braid_orbits(moduli, n) for n in range(1, last+1)]
            rows = solve('hurwitz-fp31', name, 0, last, temporary/(name+'_H0'))
            got = [(int(r['whole_b0']), int(r['full_b0'])) for r in rows]
            assert got == expected, (name, got, expected)
            p = subprocess.run([str(ROOT/'build/hurwitz-fp31'), '--instance', name,
                                '--self-test', '--progress', 'quiet'], env=ENV,
                               text=True, stdout=subprocess.PIPE,
                               stderr=subprocess.STDOUT, timeout=60)
            assert p.returncode == 0, (name, p.stdout[-5000:])
            print('PASS', name, 'independent whole/full braid orbits and group/word self-test', flush=True)
        for a, b in ((5, 7), (3, 5), (3, 7)):
            name = f'GDih{a}x{b}'
            x = solve('hurwitz-fp31', name, 2, 3, temporary/(name+'_CRT'))
            y = solve('hurwitz-fp31', f'D{a*b}', 2, 3, temporary/(name+'_cyclic'))
            assert bettis(x, 2) == bettis(y, 2), (name, x, y)
            print('PASS', name, f'= D{a*b}: whole/full H0,H1,H2 through n=3', flush=True)
        for name, moduli in requested.items():
            rows = solve('hurwitz-q', name, 1, 2, temporary/(name+'_Q'))
            for n, row in enumerate(rows, 1):
                expected = braid_orbits(moduli, n)
                assert (int(row['whole_b0']), int(row['full_b0'])) == expected
                if n == 2:
                    assert (int(row['whole_b1']), int(row['full_b1'])) == expected
            command = [str(ROOT/'build/hurwitz-zero'), '--instance', name,
                       '--k', '0', '--zero-target', '2', '--zero-no-cache',
                       '--workers', '2', '--memory-gb', '3', '--no-combined',
                       '--progress', 'quiet', '--checkpoint-dir', str(temporary/(name+'_zero'))]
            p = subprocess.run(command, env=ENV, text=True,
                               stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                               timeout=120)
            assert p.returncode in (0, 2), (command, p.stdout[-5000:])
            assert ('CERTIFIED_ZERO' in p.stdout) == (braid_orbits(moduli, 2)[1] == 0)
            print('PASS', name, 'rational backend and certified-zero backend', flush=True)
        for name in ('GDih', 'GDih1', 'GDih0x3', 'GDih3x', 'GDih3xx5',
                     'GDih-3x5', 'GDih999999999999999999999',
                     'GDih2147483647', 'GDih100000x100000'):
            p = subprocess.run([str(ROOT/'build/hurwitz-fp31'), '--instance', name,
                                '--self-test', '--progress', 'quiet'], env=ENV,
                               text=True, stdout=subprocess.PIPE,
                               stderr=subprocess.STDOUT, timeout=15)
            assert p.returncode == 1 and 'ERROR ' in p.stdout, (name, p.stdout)
        p = subprocess.run([str(ROOT/'build/hurwitz-fp31'), '--instance', 'GDih10000',
                            '--memory-gb', '0.125', '--self-test'], env=ENV, text=True,
                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=15)
        assert p.returncode == 1 and 'memory budget reached' in p.stdout
        print('PASS malformed names, integer overflow, and allocation budget checks', flush=True)


if __name__ == '__main__':
    main()
