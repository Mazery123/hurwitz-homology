#!/usr/bin/env python3
"""Plan Young strata, compute local quotients, and audit global dependencies.

Only the C++ driver performs homology computations. Existing one-block MHur
claims are imported, never recomputed by this workflow.
"""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from collections import Counter
from math import factorial, prod

ROOT = Path(__file__).resolve().parents[1]
GIVEN = {4: (17, 4), 5: (13, 2), 6: (15, 2)}


def partitions(n, largest=None):
    if not n:
        yield ()
    else:
        for a in range(min(n, largest or n), 0, -1):
            for rest in partitions(n-a, a):
                yield (a,)+rest


def atomic_json(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix+'.tmp')
    temporary.write_text(json.dumps(value, indent=2)+'\n')
    temporary.replace(path)


def covered(known, N, I):
    return N <= known[0] and I-N <= known[1]-known[0]


def plan(d, N, I):
    if d < 2 or N < 1 or not 0 <= I < N:
        raise ValueError('require d>=2, N>=1 and 0<=I<N')
    nodes = []
    for partition in partitions(d):
        blocks = [x for x in partition if x > 1]
        key = 'x'.join(map(str, blocks)) or 'empty'
        node = dict(id=key, partition=list(partition), blocks=blocks,
                    nontrivial_blocks=len(blocks), N=N, I=I,
                    branch_point_gradings=['n'+str(i+1) for i in range(len(blocks))],
                    local_stabilizers=[dict(block=i+1, transposition=[sum(blocks[:i])+1,
                                      sum(blocks[:i])+2], power=1, algebraic_degree=2,
                                      homological_degree=0) for i in range(len(blocks))],
                    quotient_order=list(range(1, len(blocks)+1)),
                    ambient_transposition_count=d*(d-1)//2,
                    ambient_restrictions_inside=sum(x*(x-1)//2 for x in blocks),
                    actual_weight_limit=N+2*len(blocks),
                    homology_limit=I+len(blocks))
        node['conjugate_subracks'] = factorial(d)//(prod(factorial(x) for x in partition)*prod(factorial(n) for n in Counter(partition).values()))
        first = 1; membership = {}
        for block, size in enumerate(blocks):
            for a in range(first, first+size):
                for b in range(a+1, first+size):
                    membership[(a,b)] = block+1
            first += size
        node['ambient_restrictions'] = [dict(transposition=[a,b], block=membership.get((a,b)),
            action='inside' if (a,b) in membership else 'zero_on_associated_stratum',
            power='inherits_ambient_power', ambient_order=i+1)
            for i,(a,b) in enumerate(( (a,b) for a in range(1,d+1) for b in range(a+1,d+1)))]
        if not blocks:
            node.update(kind='empty_stratum', status='analytic_zero_in_staircase',
                        reason='All letters absent; N>I excludes every shifted exterior class.')
        elif len(blocks) == 1:
            size = blocks[0]
            if size == 2 and N >= I+2:
                node.update(kind='one_block_external', status='analytic_Q_all_powers',
                            reason='M=positive configuration chains: H0 from n=1, H1 from n=2; square maps have full rank in these ranges.')
            else:
                known = GIVEN.get(size)
                node.update(kind='one_block_external', status='external_Q_ordinary' if known and covered(known, N, I) else 'external_bound_needed',
                            known_staircase=list(known) if known else None,
                            field='Q', stabilizer_scope='any single transposition square',
                            ordinary=True, uniform_large_powers=False,
                            reason='Existing MHur input; no one-block computation is scheduled.')
        else:
            node.update(kind='multicolored_local', status='not_run',
                        directory='local_'+key,
                        reason='Sequential reduced models; higher ranks may be settled by LES zero propagation.')
        nodes.append(node)
    return dict(schema='young_dependency_plan_v1', d=d, N=N, I=I,
                target='whole_Hurwitz_algebra', coefficient_goal='Q',
                external_MHur_inputs={str(a): dict(N=n, I=i, field='Q', ordinary=True,
                    stabilizer='any single transposition square', exponent=1,
                    provenance='user supplied', independently_recomputed=False)
                    for a, (n, i) in GIVEN.items()},
                S3=dict(provenance='user has MHur data; non-splitting', numerical_bound=None,
                        independently_recomputed=False),
                theorem_references=dict(filtration='Corollary 7.4',
                    recover_maximal='Corollary 7.5; requires I+1 on proper strata',
                    algebra_extrapolation='Theorems 3.5, 3.7; algebra hypotheses only',
                    large_powers='Lemmas 3.11, 3.12; no automatic finite module power persistence',
                    ordinary_module_warning='Section 3.3, page 24 of the available draft'),
                ambient_stabilizer_family=[dict(transposition=[a, b], square_power='to_be_justified')
                    for a in range(1, d+1) for b in range(a+1, d+1)],
                global_comparison=dict(status='pending',
                    missing=['A common ambient stabilizer family and compatible powers on every stratum.',
                             'Transport the family, powers, and quotient order to every conjugate Young subrack.',
                             'Ordinary one-block square inputs do not by themselves give uniform-power or strong module inputs.',
                             'Every use of Corollary 7.5 needs the additional proper-stratum degree.']),
                strata=nodes, ambient_Sd_certified=False)


def inspect(path):
    data = json.loads(path.read_text())
    missing = []
    for node in data['strata']:
        if node['kind'] == 'multicolored_local':
            report = path.parent/node['directory']/'certificate.json'
            if report.exists():
                value = json.loads(report.read_text())
                if value['blocks'] != node['blocks'] or (value['N'], value['I']) != (data['N'], data['I']):
                    raise ValueError('local report does not match the requested stratum')
                node['local_report'] = str(report.resolve())
                node['local_report_sha256'] = hashlib.sha256(report.read_bytes()).hexdigest()
                node['status'] = 'local_fixed_family_certified' if value['rational_staircase_certified'] else 'local_incomplete'
                node['unresolved_groups'] = value['unresolved_groups']
                node['nonzero_groups'] = value['nonzero_groups']
            if node['status'] != 'local_fixed_family_certified':
                missing.append(dict(stratum=node['id'], input='multicolored local ranks/coherences'))
        elif node['status'] == 'external_bound_needed':
            missing.append(dict(stratum=node['id'], input='one-block external ordinary staircase covering the target'))
        if node['status'] not in ('analytic_zero_in_staircase', 'analytic_Q_all_powers'):
            missing.append(dict(stratum=node['id'], input='comparison to the common ambient family/powers'))
    data['missing_dependencies'] = missing
    # A list of local finite staircases is not an ambient proof. This flag
    # deliberately remains false until a checked comparison bridge exists.
    data['ambient_Sd_certified'] = False
    return data


def main():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest='command', required=True)
    new = sub.add_parser('plan')
    for name in ('d', 'N', 'I'):
        new.add_argument('--'+name, type=int, required=True)
    new.add_argument('--output', type=Path)
    for name in ('status', 'certificate', 'compute'):
        parser = sub.add_parser(name); parser.add_argument('plan', type=Path)
        if name == 'compute':
            parser.add_argument('--type', help='e.g. 2x2, 3x2, 2x2x2; omit to compute all multicolored strata')
            parser.add_argument('--workers', type=int, default=6)
            parser.add_argument('--memory-gb', type=float, default=12)
            parser.add_argument('--prime', type=int, default=31)
            parser.add_argument('--max-weight', type=int)
    args = p.parse_args()
    if args.command == 'plan':
        data = plan(args.d, args.N, args.I)
        path = args.output or Path('runs')/f'staircase_S{args.d}_{args.N}_{args.I}'/'plan.json'
        atomic_json(path, data)
        print(path)
        for node in data['strata']:
            print(node['partition'], node['status'])
        return 0
    data = inspect(args.plan)
    if args.command == 'compute':
        found = False
        for node in data['strata']:
            if node['kind'] != 'multicolored_local' or args.type and node['id'] != args.type:
                continue
            found = True
            cmd = [str(ROOT/'build/hurwitz-staircase'), '--blocks', ','.join(map(str, node['blocks'])),
                   '--N', str(data['N']), '--I', str(data['I']), '--workers', str(args.workers),
                   '--memory-gb', str(args.memory_gb), '--prime', str(args.prime),
                   '--checkpoint-dir', str((args.plan.parent/node['directory']).resolve())]
            if args.max_weight is not None:
                cmd += ['--max-weight', str(args.max_weight)]
            result = subprocess.run(cmd)
            if result.returncode not in (0, 2):
                return result.returncode
        if not found:
            raise ValueError('no matching multicolored stratum; one-block MHur inputs are never recomputed')
        data = inspect(args.plan)
    if args.command == 'certificate':
        out = args.plan.parent/'dependency_report.json'
        atomic_json(out, data); print(out)
    print(f"S{data['d']} ({data['N']},{data['I']}): ambient certificate INCOMPLETE")
    for node in data['strata']:
        print(node['id'], node['status'])
    for item in data['missing_dependencies']:
        print('MISSING', item['stratum']+':', item['input'])
    return 2 if args.command == 'certificate' else 0


if __name__ == '__main__':
    try:
        raise SystemExit(main())
    except (ValueError, OSError, KeyError) as exc:
        print('ERROR', exc, file=sys.stderr)
        raise SystemExit(1)
