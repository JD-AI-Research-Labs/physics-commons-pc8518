#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Corank eight. Run in this directory after compiling the three C++ programs."""
from collections import Counter
import multiprocessing as mp
from pathlib import Path
import subprocess
import sys
import tempfile

import verify as v


def resolve(line):
    n, *codes = map(int, line.split())
    edges = tuple(divmod(e, 16) for e in codes)
    v.require(len(edges) == n + 7 and all(0 <= i < j < n for i, j in edges))
    stats = Counter()
    v.R[8] = (7, 26)
    v.R[9] = (1, 4)
    v.verify_kernel(8, n, edges, stats)
    return stats


def main(workers):
    here = Path(__file__).resolve().parent
    with tempfile.TemporaryDirectory() as d:
        files = [Path(d)/name for name in ('all', 'second', 'last')]
        with files[0].open('wb') as out:
            subprocess.run([str(here/'generate'), '8'], stdout=out, check=True)
        for src, dst, exe in zip(files, files[1:], ('bound', 'mobius')):
            with src.open('rb') as data, dst.open('wb') as out:
                subprocess.run([str(here/exe)], stdin=data, stdout=out, check=True)
        counts = tuple(len(p.read_bytes().splitlines()) for p in files)
        print('stages', *counts, flush=True)
        v.require(counts == (311757, 45733, 7070))
        stats = Counter()
        with mp.Pool(workers) as pool, files[2].open() as stream:
            for i, row in enumerate(pool.imap(resolve, stream, chunksize=4), 1):
                stats.update(row)
                if i % 500 == 0:
                    print('progress', i, flush=True)
    leaves = sum(stats[key] for key in ('direct', 'recip', 'fixed', 'winner'))
    v.require(i == counts[2] and stats['winner'] == 1 and
              2 * leaves == stats['nodes'] + i)
    print('nodes direct recip fixed winner')
    print(*(stats[k] for k in ('nodes', 'direct', 'recip', 'fixed', 'winner')))


if __name__ == '__main__':
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
