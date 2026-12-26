# Research notes for PC-8518

## Scope and sources

The [catalogue](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8518) asks about every fixed corank $k\ge4$ and specifies expert review. It has no official checking program. This is a partial result, resolving $4\le k\le7$. The finite cases matter because a theorem valid for all sufficiently large $k$ need not control a single prescribed small value.

The primary source is [Brown, Hickman, Sokal and Wagner, §6.2](https://arxiv.org/pdf/math/0012033#page=23). Searches by task number and by chromatic corank led to [issue 6956](https://github.com/OpenRSI-Foundation/physics-commons/issues/6956) and [issue 6955](https://github.com/OpenRSI-Foundation/physics-commons/issues/6955). The [proof accompanying issue 6956](https://github.com/DTitovAI/physics-commons-research/blob/7f83e4dc97db65e42063f19da89f857f4bf71c64/pc-8517-weighted-corank/proof.md) attributes the eventual unweighted case to [Eriksson](https://airr.science/papers/ARR-2026-5FDT2JYMVZ8R4BQ1/). No priority claim is made.

## Development and audit, 26 December 2026

1. Began with the catalogue's suggested enumeration at corank 4. A list of bounded subdivisions would leave an infinite tail unproved. Grouping by the free lengths and multiplying by a short reciprocal polynomial gave a certificate for whole tails. A second enumeration by adding ears made larger coranks feasible.
2. A trial separating radius of 3 at corank 6 failed on $K_5$ because $q=4$ is a root. Replaced that radius by $70/23$, then reran the induction from corank 2. Every comparison in the final verifier is exact.
3. Independently generated kernels through corank 5 using degree partitions, adjacency multiplicities and vertex-deletion connectivity, then compared up to relabeling. All 1, 4, 17 and 118 kernels matched. For each of them, a separate inversion over all edge subsets with component merging reproduced all the flow coefficients. The direct polynomials $(1+w)^{k+1}-w$ also passed the lower and upper radius tests for all four winners.
4. A second reader checked the reductions, enumeration, cycle supports, treatment of unbounded lengths and the closed-disk test against the code. The text distinguishes a non-strict lower bound for each winner from the strict upper bound for its competitors.
5. The final [verifier](verify.py) was run with Python 3.11 for all six coranks, using an explicit tie rule for the branching edge. The exact leaf and node counts are in [§6](README.md#6-reproduction). All required disk tests and branch-count checks passed. The counts replace preliminary counts from a different tie rule. The final review checked the source question, induction thresholds, exceptional graphs, infinite branches, integer arithmetic, and correspondence between reported output and code. No outstanding issue was found within the stated range.
