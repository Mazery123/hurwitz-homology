#!/usr/bin/env python3
"""Independently check exported cone differentials and exact field ranks.

Accepts a native cone JSON or a packaged explicit_cones.jsonl stream.
This uses plain Python elimination for independent validation, not speed.
"""
import argparse
import json
from pathlib import Path


def rank(columns, prime):
    pivots = {}
    for column in columns:
        v = dict(column)
        while v:
            pivot = min(v)
            if pivot not in pivots:
                inverse = pow(v[pivot], -1, prime)
                pivots[pivot] = {i: x * inverse % prime for i, x in v.items()}
                break
            scale = v[pivot]
            for i, value in pivots[pivot].items():
                updated = (v.get(i, 0) - scale * value) % prime
                if updated:
                    v[i] = updated
                else:
                    v.pop(i, None)
    return len(pivots)


def verify(cone):
    prime = cone['prime']
    degrees = cone['cell_h']
    h = cone['actual_h']
    columns = []
    assert len(degrees) == len(cone['boundary_columns'])
    for source, entries in enumerate(cone['boundary_columns']):
        column = {}
        for row, value in entries:
            assert 0 <= row < len(degrees)
            assert degrees[row] == degrees[source] - 1
            column[row] = (column.get(row, 0) + value) % prime
        columns.append({i: v for i, v in column.items() if v})
    for column in columns:
        squared = {}
        for middle, x in column.items():
            for row, y in columns[middle].items():
                squared[row] = (squared.get(row, 0) + x * y) % prime
        assert not any(squared.values()), 'differential does not square to zero'
    outgoing = rank((c for i, c in enumerate(columns) if degrees[i] == h), prime)
    incoming = rank((c for i, c in enumerate(columns) if degrees[i] == h + 1), prime)
    dimension = degrees.count(h)
    assert (dimension, outgoing, incoming, dimension - outgoing - incoming) == (
        cone['chain_dimension_h'], cone['rank_d_h'],
        cone['rank_d_h_plus_1'], cone['betti'])
    assert cone['actual_m'] == sum(cone['actual_multidegree'])
    assert cone['j'] == cone['directions_mask'].bit_count()
    assert cone['normalized_n'] == cone['actual_m'] - cone['A']
    assert cone['normalized_i'] == h - cone['j']


def exports(path):
    if path.suffix == '.jsonl':
        with path.open() as stream:
            for line in stream:
                item = json.loads(line)
                yield item['file'], item['cone']
    else:
        yield path.name, json.loads(path.read_text())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('path', type=Path)
    parser.add_argument('--limit', type=int, help='check only this many records')
    args = parser.parse_args()
    checked = 0
    for name, cone in exports(args.path):
        if args.limit is not None and checked >= args.limit:
            break
        try:
            verify(cone)
        except Exception as error:
            raise RuntimeError(f'{name}: validation failed') from error
        checked += 1
        if checked % 100 == 0:
            print(f'checked={checked}', flush=True)
    print(json.dumps({'checked_matrices': checked, 'all_checked_passed': True,
                      'limited': args.limit is not None}), flush=True)


if __name__ == '__main__':
    main()
