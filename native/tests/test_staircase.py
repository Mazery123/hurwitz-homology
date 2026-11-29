"""Small independent bar oracles; production uses resolution paths only."""
from functools import lru_cache
from itertools import product
from pathlib import Path
import csv
import json
import os
import subprocess
import tempfile
import signal
import time

ROOT = Path(__file__).resolve().parents[1]


def rank(columns, prime=31):
    pivots = {}
    for col in columns:
        v = {i: x % prime for i, x in col.items() if x % prime}
        while v:
            i = min(v)
            if i not in pivots:
                inv = pow(v[i], -1, prime)
                pivots[i] = {j: x*inv % prime for j, x in v.items()}
                break
            scale = v[i]
            for j, x in pivots[i].items():
                z = (v.get(j, 0)-scale*x) % prime
                if z:
                    v[j] = z
                else:
                    v.pop(j, None)
    return len(pivots)


def oracle(blocks, *, two_sided_three=False):
    edges = []
    colors = []
    offset = 0
    for c, size in enumerate(blocks):
        for i in range(offset, offset+size):
            for j in range(i+1, offset+size):
                edges.append((i, j)); colors.append(c)
        offset += size
    chosen = [colors.index(c) for c in range(len(blocks))]
    rack = []
    for u, v in edges:
        row = []
        for x, y in edges:
            action = lambda a: v if a == u else u if a == v else a
            row.append(edges.index(tuple(sorted((action(x), action(y))))))
        rack.append(row)

    @lru_cache(None)
    def unshuffle(word, left):
        out = {}
        def visit(pos, a, b, past, sign):
            if pos == len(word):
                key = (a, b); out[key] = out.get(key, 0)+sign
                return
            x = word[pos]
            if len(a) < left:
                old = x
                for y in reversed(past):
                    old = rack[y].index(old)
                visit(pos+1, a+(old,), b, past, sign)
            if len(b) < len(word)-left:
                visit(pos+1, a, b+(x,), past+(x,), sign*(-1)**(left-len(a)))
        visit(0, (), (), (), 1)
        return {k: v for k, v in out.items() if v}

    def full(word):
        parent = list(range(offset))
        def root(a):
            while parent[a] != a:
                a = parent[a]
            return a
        for a in word:
            x, y = edges[a]; parent[root(x)] = root(y)
        first = 0
        for size in blocks:
            if len({root(x) for x in range(first, first+size)}) != 1:
                return False
            first += size
        return True

    @lru_cache(None)
    def chains(weight, max_h):
        total = sum(weight)
        if min(weight) < 0:
            return {}
        words = []
        for word in product(range(len(edges)), repeat=total):
            if tuple(sum(colors[a] == c for a in word) for c in range(len(blocks))) == weight and full(word):
                words.append(word)
        out = {}
        for h in range(min(max_h, total-1)+1):
            for word in words:
                for cuts in range(1 << max(0, total-1)):
                    if total-1-cuts.bit_count() != h:
                        continue
                    pieces = []; start = 0
                    for pos in range(total-1):
                        if cuts & (1 << pos):
                            pieces.append(word[start:pos+1]); start = pos+1
                    pieces.append(word[start:])
                    out[tuple(pieces)] = h
        return out

    def quotients(weight, max_h, directions=(0, 1), powers=None):
        powers = powers or (1,)*len(blocks)
        assert len(directions) <= 2 or max_h <= 1 or two_sided_three
        cells = {}
        for mask in range(1 << len(directions)):
            w = list(weight)
            for a, direction in enumerate(directions):
                if mask & (1 << a):
                    w[direction] -= 2*powers[direction]
            if min(w) < 0:
                continue
            for bar, h in chains(tuple(w), max_h+1-mask.bit_count()).items():
                cells[(mask, bar)] = h+mask.bit_count()
        ids = {key: i for i, key in enumerate(cells)}
        d = {}
        for key, h in cells.items():
            mask, bar = key; col = {}
            def add(target, value):
                assert target in cells, (target, weight)
                i = ids[target]; col[i] = col.get(i, 0)+value
            for pos, word in enumerate(bar):
                for left in range(1, len(word)):
                    for (a, b), value in unshuffle(word, left).items():
                        add((mask, bar[:pos]+(a, b)+bar[pos+1:]), value*(-1)**(pos+1+mask.bit_count()))
            for a, direction in enumerate(directions):
                if mask & (1 << a):
                    u = ((chosen[direction],),)*(2*powers[direction])
                    # Independent two-sided model: first on the left,
                    # second on the right. Its square commutes strictly.
                    if two_sided_three and len(directions) == 3:
                        target = u+bar if a < 2 else bar+u
                        if a == 0:
                            sign = (-1)**(bool(mask & 2)+bool(mask & 4))
                        elif a == 1:
                            sign = (-1)**bool(mask & 4)
                        else:
                            sign = 1
                    else:
                        target = u+bar if a == 0 or len(directions)>2 else bar+u
                        sign = (-1)**((mask >> (a+1)).bit_count())
                        if len(directions)>2:
                            sign *= (-1)**mask.bit_count()
                    add((mask ^ (1 << a), target), sign)
            if len(directions)>2:
                for a, da in enumerate(directions):
                    for b in range(a+1, len(directions)):
                        if mask & (1 << a) and mask & (1 << b):
                            if two_sided_three and len(directions) == 3 and (a,b) != (0,1):
                                continue
                            db = directions[b]
                            word = [chosen[da]]*(2*powers[da])+[chosen[db]]*(2*powers[db])
                            if two_sided_three and len(directions) == 3:
                                sign = (-1)**(1+bool(mask & 4))
                            else:
                                sign = (-1)**(mask.bit_count()+1+(mask >> (a+1)).bit_count()+(mask >> (b+1)).bit_count())
                            for k in range(2*powers[db]):
                                for pos in range(2*powers[da]+k-1, k-1, -1):
                                    parts = []; i = 0
                                    while i < len(word):
                                        length = 2 if i == pos else 1
                                        parts.append(tuple(word[i:i+length])); i += length
                                    add((mask ^ (1 << a) ^ (1 << b), tuple(parts)+bar), sign*(-1)**(pos+1))
                                    word[pos], word[pos+1] = word[pos+1], word[pos]
            d[ids[key]] = {i: v % 31 for i, v in col.items() if v % 31}
        for col in d.values():
            residual = {}
            for i, x in col.items():
                for j, y in d[i].items():
                    residual[j] = (residual.get(j, 0)+x*y) % 31
            assert not any(residual.values()), 'independent cone differential does not square to zero'
        answer = []
        for h in range(max_h+1):
            dimension = sum(degree == h for degree in cells.values())
            r = rank([d[ids[key]] for key, degree in cells.items() if degree == h])
            rp = rank([d[ids[key]] for key, degree in cells.items() if degree == h+1])
            answer.append(dimension-r-rp)
        return answer
    return quotients


def run(directory, blocks, N=4, I=1, extra=(), workers=2):
    command = [str(ROOT/'build/hurwitz-staircase'), '--blocks', ','.join(map(str, blocks)),
               '--N', str(N), '--I', str(I), '--all-groups', '--workers', str(workers),
               '--memory-gb', '3', '--checkpoint-dir', str(directory), '--progress', 'quiet', *extra]
    p = subprocess.run(command, cwd=ROOT, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                       text=True, timeout=240)
    assert p.returncode in (0, 2), p.stdout[-4000:]
    rows = {(tuple(json.loads(r['multidegree'])), int(r['homological_degree'])): r
            for r in csv.DictReader((directory/'queries.csv').open())}
    return rows


if __name__ == '__main__':
    with tempfile.TemporaryDirectory(prefix='young-staircase-') as temporary:
        temp = Path(temporary)
        for blocks, weights in [((2,), [(1,), (2,), (3,), (4,), (5,)]),
                                 ((2, 2), [(1, 1), (2, 2), (3, 2), (3, 3)]),
                                 ((3, 2), [(2, 1), (2, 2), (3, 1), (3, 2)])]:
            rows = run(temp/str(blocks), blocks, extra=['--max-weight', '6', '--verify-reductions'])
            direct = oracle(blocks)
            for weight in weights:
                values = direct(weight, 2, tuple(range(len(blocks))))
                for h, value in enumerate(values):
                    row = rows.get((weight, h))
                    if row is not None:
                        assert int(row['upper_Fp']) == value and row['exact_Fp'] == '1', (blocks, weight, h, value, row)
            print('PASS independent full-monodromy bar/cone comparison:', blocks, flush=True)
        rows = run(temp/'mixed-active', (3, 2), extra=['--max-weight', '7', '--verify-reductions'])
        assert [int(rows[((4, 3), h)]['upper_Fp']) for h in range(2)] == oracle((3, 2))((4, 3), 1)
        print('PASS mixed S3 x S2 with both quotient maps active', flush=True)
        rows = run(temp/'three', (2, 2, 2), N=3, I=0)
        direct = oracle((2, 2, 2))
        for weight in [(1, 1, 1), (3, 1, 1), (3, 3, 1), (3, 3, 3)]:
            values = direct(weight, 1, (0, 1, 2))
            for h, value in enumerate(values):
                row = rows[(weight, h)]
                assert row['exact_Fp']=='1' and int(row['upper_Fp'])==value, (weight,h,value,row)
        assert all(rows[((3, 3, 3), h)]['exact_Fp']=='1' for h in range(2))
        print('PASS genuine three-direction reduced transfer in H0,H1; higher-degree bounds remain labelled', flush=True)
        reverse = run(temp/'reverse', (2, 2), extra=['--max-weight', '6', '--order', '2,1', '--verify-reductions'])
        expected = oracle((2, 2))((3, 3), 2, (1, 0))
        assert [int(reverse[((3,3),h)]['upper_Fp']) for h in range(3)]==expected
        power = run(temp/'powers', (2, 2), extra=['--max-weight', '8', '--powers', '2,1'])
        expected = oracle((2, 2))((5, 3), 1, (0, 1), (2, 1))
        assert [int(power[((5,3),h)]['upper_Fp']) for h in range(2)]==expected
        print('PASS specified quotient order and unequal stabilizer powers', flush=True)
        negative = run(temp/'negative', (2,2,2), N=1, I=0)
        corner = negative[((2,1,1),0)]
        assert corner['required']=='1' and corner['normalized_n']=='-2' and corner['normalized_i']=='-3'
        assert corner['upper_Fp']=='1'
        print('PASS negative normalized staircase coordinates', flush=True)
        fresh = temp/'fresh'; resumed = temp/'resumed'
        expected = run(fresh, (2, 2), extra=['--max-weight', '7'])
        run(resumed, (2, 2), extra=['--max-weight', '4'], workers=1)
        actual = run(resumed, (2, 2), extra=['--max-weight', '7'], workers=3)
        assert actual == expected
        assert (fresh/'resolution.bin').read_bytes() == (resumed/'resolution.bin').read_bytes()
        assert run(resumed, (2, 2), extra=['--max-weight', '7']) == actual
        print('PASS changed-worker resume and exact cached query reuse', flush=True)
        # Discarding rank answers reuses the persisted reduced operations.
        snapshots = {f.name: f.read_bytes() for f in (resumed/'models').glob('*.bin')}
        for f in resumed.glob('queries_*.bin'):
            f.unlink()
        assert run(resumed, (2, 2), extra=['--max-weight', '7']) == actual
        assert snapshots == {f.name: f.read_bytes() for f in (resumed/'models').glob('*.bin')}
        # Valid CRCs are insufficient if two different operation windows are
        # exchanged: the mathematical cache identity must reject the swap.
        source_tag = next(resumed.glob('queries_*.bin')).stem.split('_src')[1]
        model_files = list((resumed/'models').glob('*src'+source_tag+'_reduced.bin'))
        assert len(model_files)>1
        a,b=model_files[:2]; da,db=a.read_bytes(),b.read_bytes();a.write_bytes(db);b.write_bytes(da)
        for f in resumed.glob('queries_*.bin'):
            f.unlink()
        mismatch = subprocess.run([str(ROOT/'build/hurwitz-staircase'),'--blocks','2,2','--N','4','--I','1','--max-weight','7','--all-groups','--checkpoint-dir',str(resumed)],cwd=ROOT,capture_output=True,text=True)
        assert mismatch.returncode==1 and 'configuration or source mismatch' in mismatch.stderr
        a.write_bytes(da);b.write_bytes(db)
        run(resumed,(2,2),extra=['--max-weight','7'])
        f = next(resumed.glob('queries_*.bin')); data = bytearray(f.read_bytes()); data[-1] ^= 1; f.write_bytes(data)
        error = subprocess.run([str(ROOT/'build/hurwitz-staircase'), '--blocks', '2,2', '--N', '4', '--I', '1', '--max-weight', '7',
                                '--checkpoint-dir', str(resumed)], cwd=ROOT, capture_output=True, text=True)
        assert error.returncode == 1 and 'checksum' in error.stderr
        print('PASS operation checkpoint reuse and corrupt rank-cache rejection', flush=True)
        # A purely ordinary H0 module staircase need not persist for powers.
        def module_quotient(m, h, e):
            dims = lambda n: int(n in (1, 3))
            rk = int(e == 1 and m == 3)
            return dims(m)-rk if h == 0 else dims(m-2*e)-rk if h == 1 else 0
        def finite_staircase(e):
            W = 1+2*e
            return all(module_quotient(m, h, e) == 0 for m in range(W+1)
                       for h in range(max(0, 1-W+m)+1) if h <= 1-W+m)
        assert finite_staircase(1) and not finite_staircase(2)
        # M=k[x]/(x^2), generator weight 1, x weight 2, all in H0.
        assert module_quotient(5, 1, 1) == 1
        print('PASS proof guard against ordinary-module power/strong inference', flush=True)

        # Planner includes triples and higher Young products without scheduling
        # separate one-block MHur computations.
        for d in (4, 5, 6, 8):
            path = temp/f'plan{d}.json'
            subprocess.run(['python3', str(ROOT/'tools/staircase.py'), 'plan', '--d', str(d), '--N', '17', '--I', '4', '--output', str(path)], check=True, stdout=subprocess.DEVNULL)
            planned = json.loads(path.read_text())
            assert len(planned['ambient_stabilizer_family']) == d*(d-1)//2
            if d >= 6:
                assert any(n['blocks'] == [2]*(d//2) for n in planned['strata'])
            assert not planned['ambient_Sd_certified']
        print('PASS complete partition-type enumeration and conservative theorem dependencies', flush=True)
        reference_dir = temp/'panel-reference'
        reference = run(reference_dir, (2,2), N=17, I=4)
        interrupted = temp/'interrupted'
        log = temp/'interrupt.log'
        env = dict(os.environ, HUR_PARTIAL_MIN_ENTRIES='0')
        for key in ('HUR_THREAD_BUDGET', 'HUR_CERT_WORKERS'):
            env.pop(key, None)
        cmd = [str(ROOT/'build/hurwitz-staircase'), '--blocks','2,2','--N','17','--I','4',
               '--workers','1','--memory-gb','3','--checkpoint-dir',str(interrupted),
               '--sector-checkpoint-seconds','.001']
        with log.open('w') as stream:
            process = subprocess.Popen(cmd, cwd=ROOT, env=env, stdout=stream, stderr=subprocess.STDOUT)
            deadline = time.monotonic()+40
            while process.poll() is None and time.monotonic()<deadline:
                if 'PARTIAL_SAVED' in log.read_text():
                    process.send_signal(signal.SIGINT); break
                time.sleep(.02)
            code = process.wait(timeout=30)
        assert code == 130 and list(interrupted.rglob('*.panels')), log.read_text()[-3000:]
        resumed_rows = run(interrupted, (2,2), N=17, I=4, workers=3)
        assert resumed_rows == reference
        assert (interrupted/'resolution.bin').read_bytes() == (reference_dir/'resolution.bin').read_bytes()
        print('PASS SIGINT during initial panels and byte-identical changed-worker continuation', flush=True)
