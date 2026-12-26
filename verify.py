#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Exhaustive integer verification for PC-8518. Python 3.9+."""

from collections import Counter
from functools import lru_cache
from itertools import combinations_with_replacement
from math import comb, gcd
import sys


# Reciprocal radii. The last entry only gives an upper bound on the winner.
R = {2: (3, 7), 3: (3, 7), 4: (3, 7), 5: (3, 8),
     6: (23, 70), 7: (3, 10), 8: (27, 100)}


def require(ok, *data):
    if not ok:
        raise ArithmeticError(data)


def canonical(n, edges):
    """Deduplicate by a relabeling, with adjacency counts for refinement."""
    counts = [[0] * n for _ in range(n)]
    for i, j in edges:
        counts[i][j] += 1
        counts[j][i] += 1

    def refine(cells):
        while True:
            finer = []
            for group in cells:
                bins = {}
                for i in group:
                    key = tuple(sum(counts[i][u] for u in cell) for cell in cells)
                    bins.setdefault(key, []).append(i)
                finer.extend(bins[k] for k in sorted(bins))
            if len(finer) == n:
                label = {v: i for i, (v,) in enumerate(finer)}
                return tuple(sorted((min(a, b), max(a, b))
                                    for a, b in ((label[i], label[j]) for i, j in edges)))
            if len(finer) == len(cells):
                break
            cells = finer
        _, pos = min((len(g), i) for i, g in enumerate(cells) if len(g) > 1)
        group = cells[pos]
        return min(refine(cells[:pos] + [[u], [v for v in group if v != u]]
                          + cells[pos+1:]) for u in group)
    return refine([list(range(n))])


@lru_cache(maxsize=None)
def kernels(k):
    if k == 2:
        return ((2, ((0, 1),) * 3),)
    out = set()
    for n, edges in kernels(k - 1):
        for i, j in combinations_with_replacement(range(n + len(edges)), 2):
            if i == j < n:
                continue
            add = list(edges)
            new = n
            chosen = []
            for site in (i, j):
                if site < n:
                    chosen.append(site)
                else:
                    a, b = add[site - n]
                    add[site - n] = (a, new)
                    add.append((new, b))
                    chosen.append(new)
                    new += 1
            add.append(tuple(chosen))
            out.add((new, canonical(new, add)))
    return tuple(sorted(out))


def flows(n, edges):
    """Return h_A(1-t) as integer coefficient lists indexed by bit masks."""
    # Fundamental binary cycles from a spanning tree.
    reach = {0: 0}
    tree = 0
    while len(reach) < n:
        old = len(reach)
        for i, (u, v) in enumerate(edges):
            if (u in reach) != (v in reach):
                if v in reach:
                    u, v = v, u
                reach[v] = reach[u] ^ (1 << i)
                tree |= 1 << i
        require(len(reach) > old, edges)
    cycles = [0]
    for i, (u, v) in enumerate(edges):
        if not (tree >> i & 1):
            mask = reach[u] ^ reach[v] ^ (1 << i)
            cycles += [other ^ mask for other in cycles]
    # The union closure is precisely the set of cyclic supports.
    support = {0}
    for mask in cycles:
        if mask not in support:
            support.update([v | mask for v in support])
    # Invert q^nullity = sum of h on all cyclic subsets.
    out = {}
    for mask in sorted(support):
        count = sum(1 for c in cycles if c | mask == mask)
        rank = count.bit_length() - 1
        require(count == 1 << rank)
        row = [comb(rank, i) * (-1)**i for i in range(rank + 1)]
        for sub, poly in out.items():
            if sub | mask == mask:
                for i, v in enumerate(poly):
                    row[i] -= v
        out[mask] = row
    return out


def fix(Q, bit):
    """Set one excess length to zero and combine the two masks."""
    out = {m: p.copy() for m, p in Q.items() if not (m & bit)}
    for m, p in Q.items():
        if m & bit:
            d = out.setdefault(m ^ bit, {})
            for i, v in p.items():
                d[i] = d.get(i, 0) + v
    return {m: {i: v for i, v in p.items() if v}
            for m, p in out.items() if any(p.values())}


def schur(P, a, b):
    """Does P have no zero in the closed disk of radius a/b?"""
    d = max(P)
    row = [P.get(i, 0) * a**i * b**(d-i) for i in range(d + 1)]
    while len(row) > 1:
        A, B = row[0], row[-1]
        if abs(B) >= abs(A):
            return False
        row = [A*p - B*q for p, q in zip(row[:-1], reversed(row))]
        g = gcd(*row)
        row = [p // g for p in row]
    return row[0] != 0


def weights(d, a, b):
    return [a**i * b**(d-i) for i in range(d + 1)]


def reciprocal_test(Q, degree, a, b):
    if len(Q[0]) == 1:
        return False
    inverse = [1]
    for N in (3, 12, 32):
        for i in range(len(inverse), N + 1):
            inverse.append(-sum(v * inverse[i-j]
                                for j, v in Q[0].items() if 1 <= j <= i))
        wt = weights(degree + N, a, b)
        total = 0
        for p in Q.values():
            product = [0] * len(wt)
            for j, v in p.items():
                for i, c in enumerate(inverse):
                    product[i+j] += v * c
            total += sum(abs(c) * w for c, w in zip(product, wt))
            if total >= 2 * wt[0]:
                break
        if total < 2 * wt[0]:
            return True
    return False


def verify_kernel(k, n, edges, stats):
    a, b = R[k]
    L = tuple(2 if edges.count(e) > 1 else 1 for e in edges)
    initial = {}
    for mask, row in flows(n, edges).items():
        s = sum(x for i, x in enumerate(L) if mask >> i & 1)
        require(not mask or s >= len(row))
        initial[mask] = {s-i: v for i, v in enumerate(row) if v}

    def visit(Q, bits, lengths):
        stats["nodes"] += 1
        require(Q[0][0] == 1)
        if not bits:
            require(len(Q) == 1)
            if n == 2 and k >= 4 and all(x == 2 for x in lengths):
                require(not schur(Q[0], a, b) and schur(Q[0], *R[k+1]), k)
                stats["winner"] += 1
            else:
                require(schur(Q[0], a, b), k, edges, lengths)
                stats["fixed"] += 1
            return
        degree = max(max(p) for p in Q.values())
        wt = weights(degree, a, b)
        masses = {m: sum(abs(c) * wt[i] for i, c in p.items()) for m, p in Q.items()}
        if sum(masses.values()) < 2 * wt[0]:
            stats["direct"] += 1
            return
        if reciprocal_test(Q, degree, a, b):
            stats["recip"] += 1
            return
        bit = max(bits, key=lambda x: (sum(v for m, v in masses.items() if m & x), -x))
        visit(fix(Q, bit), bits - {bit}, lengths)
        # Complementary case: raise this lower bound, retaining the free bit.
        tail = {m: ({j+1: v for j, v in p.items()} if m & bit else p)
                for m, p in Q.items()}
        visit(tail, bits, tuple(x + int((1 << i) == bit) for i, x in enumerate(lengths)))

    visit(initial, {1 << i for i in range(len(edges))}, L)


def main(last):
    require(2 <= last <= 7)
    print("k kernels nodes direct recip fixed winner")
    for k in range(2, last + 1):
        stats = Counter()
        for n, edges in kernels(k):
            require(len(edges) - n + 1 == k)
            verify_kernel(k, n, edges, stats)
        t = len(kernels(k))
        leaves = sum(stats[key] for key in ("direct", "recip", "fixed", "winner"))
        require(2 * leaves == stats["nodes"] + t)
        require(stats["winner"] == int(k >= 4))
        print(k, t, *(stats[key] for key in ("nodes", "direct", "recip", "fixed", "winner")),
              flush=True)


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 7)
