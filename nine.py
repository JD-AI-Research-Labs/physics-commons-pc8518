#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Corank nine. Compile the C++17 programs listed in nine.md first."""
from collections import Counter
import multiprocessing as mp
from pathlib import Path
import subprocess
import sys
import tempfile

import verify as v

HERE = Path(__file__).resolve().parent


def coefficients(n, edges):
    data = ' '.join(map(str, [n] + [16*i+j for i, j in edges]))
    output = subprocess.check_output([str(HERE/'polys')], input=data.encode('ascii'))
    rows = {}
    for line in output.splitlines():
        mask, *coeffs = map(int, line.split())
        v.require(coeffs and abs(coeffs[-1]) == 1 and mask not in rows)
        rows[mask] = coeffs
    v.require(rows.get(0) == [1])
    return rows


def resolve(line):
    n, *codes = map(int, line.split())
    edges = tuple(divmod(e, 16) for e in codes)
    v.require(len(edges) == n + 8 and all(0 <= i < j < n for i, j in edges))
    stats = Counter()
    v.R[9] = (1, 4)
    v.R[10] = (4, 17)
    v.flows = coefficients
    v.verify_kernel(9, n, edges, stats)
    return stats


def finish(path, workers):
    stats = Counter()
    with mp.Pool(workers) as pool, path.open() as stream:
        for i, row in enumerate(pool.imap(resolve, stream, chunksize=4), 1):
            stats.update(row)
            if i % 500 == 0:
                print('progress', i, flush=True)
    leaves = sum(stats[key] for key in ('direct', 'recip', 'fixed', 'winner'))
    v.require(i == sum(1 for _ in path.open()) and stats['winner'] == 1 and
              2 * leaves == stats['nodes'] + i)
    print('nodes direct recip fixed winner')
    print(*(stats[k] for k in ('nodes', 'direct', 'recip', 'fixed', 'winner')))


def main(workers):
    with tempfile.TemporaryDirectory() as d:
        files = [Path(d)/name for name in ('all', 'second', 'third', 'last')]
        with files[0].open('wb') as out:
            subprocess.run([str(HERE/'generate'), '9'], stdout=out, check=True)
        for src, dst, exe in zip(files, files[1:], ('bound9', 'active', 'single')):
            with src.open('rb') as data, dst.open('wb') as out:
                subprocess.run([str(HERE/exe)], stdin=data, stdout=out, check=True)
        counts = tuple(sum(1 for _ in p.open('rb')) for p in files)
        print('stages', *counts, flush=True)
        v.require(counts[0] == 6803203 and all(a >= b > 0 for a,b in zip(counts, counts[1:])))
        finish(files[-1], workers)


if __name__ == '__main__':
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
