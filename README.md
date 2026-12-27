# Extremal chromatic radii at coranks four through nine

**New cases.** [Corank eight](eight.md) and [corank nine](nine.md) have unique extremal cyclic blocks $K_{2,9}$ and $K_{2,10}$, respectively. Their radii lie in $[26/7,4)$ and $[4,17/4)$. Every competing cyclic structure has radius below the respective left endpoint. Both proofs use the smaller coranks below. [Issue 9624](https://github.com/OpenRSI-Foundation/physics-commons/issues/9624) by Zhang and Cui also covers coranks four through seven. The general question remains open. This certificate goes through nine.

**Partial result for [Physics Commons PC-8518](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8518).** Write $\rho(G)$ for the maximum of $|q-1|$ over zeros of the chromatic polynomial of a nonempty finite loopless graph $G$, and $k=|E|-|V|+c(G)$ for its corank.

**Theorem.** For $4\le k\le7$ the largest possible radius is $\rho(K_{2,k+1})$. A graph attains it precisely when its only block containing a cycle is $K_{2,k+1}$. In fact, every other graph has radius strictly less than the listed $T_k$, while the winner has radius at least $T_k$.

| Corank $k$ | Separating radius $T_k$ |
|---:|---:|
| 4 | $7/3$ |
| 5 | $8/3$ |
| 6 | $70/23$ |
| 7 | $10/3$ |

This covers arbitrarily many vertices and arbitrarily long subdivisions. The certificate uses integer arithmetic. The key is to keep each path length as an independent variable until a polynomial norm inequality certifies an entire infinite set of length choices.

The question comes from [Brown, Hickman, Sokal and Wagner, Conjecture 6.3](https://arxiv.org/pdf/math/0012033#page=23). The [PC-8517 submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/6956) states eventual extremality and credits Eriksson for the eventual unweighted case. The [PC-8516 submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/6955) treats generalized theta graphs with at least nine paths. We do not use either result. The present proof covers **all** graph structures in the four stated cases. For the two further cases see [corank eight](eight.md) and [corank nine](nine.md).

## 1. Reductions

Set $T_2=T_3=7/3$. We also certify $\rho(G)<7/3$ at coranks 2 and 3. At coranks 0 and 1 we have $\rho(G)\le1$ by the formulas for trees and cycles. Proceed by increasing corank. Each winner in the table has radius strictly **below** the next threshold, with $T'_8=100/27$ as an extra upper bound on the final winner. This too will be certified.

The chromatic polynomial multiplies under disjoint union. At a join along one vertex it is the product divided by $q$, by fixing that vertex's color. Corank adds in both operations. Thus multiple cyclic blocks reduce the question to smaller coranks. Isolated vertices and tree attachments have no effect outside $|q-1|\le1$. An original parallel edge can be deleted without changing the polynomial, lowering the corank. We need only consider a single simple 2-connected block of corank $k\ge2$.

Suppress all degree-two vertices, replacing their maximal chains by edges. The resulting **kernel** is connected, has minimum degree at least three, and has no cut vertex. No chain can return to the same branch vertex since that would separate its interior from the rest of the block. The kernel may have parallel edges and can have just two vertices. If it has $n$ vertices and $m$ edges then $m-n+1=k$, $n\le2k-2$ and $m\le3k-3$.

An edge $e$ represents a path of length $s_e\ge1$. Suppose one of a parallel family has length one. Its endpoints must then have different colors. Removing another path of that family, including its internal vertices, lowers the corank by one. The polynomial of the original graph equals that of the smaller graph times
$$
 \frac{(q-1)^s-(-1)^s}{q},
$$
where $s$ is the removed length. This is the path count for different terminal colors, derived below. Its zeros have $|q-1|\le1$. Consequently we may use the lower length bounds
$$
 L_e=2\ \text{in a parallel family},\qquad L_e=1\ \text{otherwise}.
$$

## 2. Enumerating all kernels

The only kernel at corank 2 is the triple edge. To increase corank by one, choose two distinct points, each either a vertex or an interior point of an edge. Subdivide at the interior points and insert a new edge between the chosen points. Both points may be interior to the same edge.

For completeness, start in any target kernel with a cycle, allowing a pair of parallel edges. While vertices are missing, any connected component outside the current subgraph attaches to at least two distinct vertices of the subgraph, since the kernel has no cut vertex. Add a path between two such attachments with all internal vertices new. Finally add unused edges individually. Each addition increases the corank by one and preserves connectivity after deletion of any single vertex. In the last step no internal vertex is new, by the minimum degree condition in the target. For $k>2$ the preceding subgraph has corank $k-1\ge2$. Suppressing its degree-two vertices therefore gives a smaller kernel, and marking the two endpoints of the last edge reconstructs the target by the operation above.

In [verify.py](verify.py), **kernels** enumerates these pairs with repetition, forbidding only a repeated vertex. Choosing the same edge twice simply inserts two successive subdivision points. **canonical** relabels vertices and sorts the edges before deduplication. Every output is a permutation of the input with multiplicities preserved, so equality of outputs only identifies isomorphic kernels. Completeness does not depend on removing every duplicate.

## 3. A polynomial for unbounded subdivisions

Set $w=-1/(q-1)$. For integer $q\ge2$, the number of colorings of a path of length $s$ with terminal colors $i,j$ is
$$
 \frac{(q-1)^s}{q}\left[1+w^s(q\,\mathbf1_{i=j}-1)\right].
$$
Indeed, the one-step matrix is the all-ones matrix minus the identity, with eigenvalues $q-1$ on constants and $-1$ on their orthogonal complement.

For $A\subseteq E$ let $\nu(A)=|A|-n+c(A)$, counting isolated vertices in the spanning subgraph. Put
$$
 h_A(q)=\sum_{B\subseteq A}(-1)^{|A|-|B|}q^{\nu(B)},\qquad
 F(w)=\sum_{A\subseteq E}h_A(1-1/w)\,w^{\sum_{e\in A}s_e}.
$$
Then the subdivided graph has chromatic polynomial
$$
 P_G(q)=q^{n-m}(q-1)^{\sum_e s_e}F(w).
$$
To see this, average the product of path counts over independent uniform colors on the kernel vertices and multiply by $q^n$. In the bracket expansion choose the $w^{s_e}$ terms on $A$, then the equality indicators on $B\subseteq A$. The equalities hold with probability $q^{c(B)-n}$. This gives the identity, which extends rationally in $q$. Since $\nu(B)\le\nu(A)<|A|$ for nonempty $A$ in a loopless kernel, $F$ is a polynomial with $F(0)=1$.

The routine **flows** computes the coefficients of $h_A(1-t)$ in $t$. If $A$ has a bridge, toggling that edge in $B$ leaves $\nu(B)$ unchanged, giving $h_A=0$. Every remaining support is a union of cycles. To generate them, enumerate the binary cycle space by taking all XOR sums of fundamental cycles of a spanning tree. Each non-tree edge gives one independent cycle, and these span since an even subgraph supported on the tree must be empty. Close their edge sets under unions, including the empty support. These are precisely the bridgeless supports. The number of binary cycle vectors contained in $A$ is $2^{\nu(A)}$, by the same basis argument on its components. Finally use
$$
 h_A(q)=q^{\nu(A)}-\sum_{B\subsetneq A}h_B(q),
$$
by subset inversion. Integer bit-mask order puts proper subsets first.

## 4. Certifying infinite families

Write $r=1/T_k=a/b$ and use $r=3/7$ for $k=2,3$. The target exclusion disk is $|w|\le r$. At a node some lengths are fixed, while each free length is its current lower bound plus an arbitrary $d_e\in\mathbb Z_{\ge0}$. Group the terms by their free edges to write
$$
 F(w)=\sum_{M\subseteq\mathrm{free}}Q_M(w)\,w^{\sum_{e\in M}d_e}.
$$
Initially $Q_A=h_A(1-1/w)w^{\sum_{e\in A}L_e}$. Throughout, $Q_\varnothing(0)=1$ and the other polynomials have zero constant coefficient.

For a polynomial $U$ use $\|U\|_r=\sum_i |[w^i]U|r^i$. For **any** polynomial $S$ with $S(0)=1$, the sufficient test
$$
 \sum_M \|S Q_M\|_r < 2
$$
proves $F$ has no zero in the disk for any of the remaining choices. Indeed the constant 1 is already included, so $|SF-1|<1$ there. The code tries $S=1$ and then truncations of the formal reciprocal of $Q_\varnothing$ at degrees 3, 12 and 32. The reciprocal is just a way to find the test polynomial. No convergence estimate is needed. With a common degree bound $D$, all comparisons multiply through by $b^D$.

If the test does not certify the node, choose a free edge $e$ and split.

* For $d_e=0$, combine $Q_M$ and $Q_{M\cup\{e\}}$ by addition and remove the free edge.
* For $d_e\ge1$, increment the lower bound and multiply every $Q_M$ with $e\in M$ by $w$. The new excess length still ranges from zero to infinity.

This partitions every remaining possibility. The choice of edge by largest total norm of the containing terms affects only efficiency. No maximum length or numerical tolerance is imposed.

## 5. Fixed lengths and the exceptional graphs

With all lengths fixed, **schur** decides closed-disk exclusion exactly. For a polynomial $P$ of degree $D$ form $p(z)=b^D P(az/b)$. For its real coefficient list $p_0,\dots,p_d$, the necessary strict inequality $|p_0|>|p_d|$ at positive degree follows from the product of root moduli when all roots lie outside the closed unit disk. If it holds, pass to
$$
 p_0p(z)-p_d z^d p(1/z),
$$
dropping the canceled top coefficient and dividing by the integer coefficient gcd. The two polynomials before and after the step vanish at exactly the same points **on** the unit circle, by the strict inequality and equality of the moduli of $p$ and its reversal there. In the absence of boundary zeros, Rouché's theorem gives equal counts of interior zeros. This proves equivalence of closed-disk exclusion at each step, ending with a nonzero constant. A trailing zero in a list simply drops out by the same formula.

The only permitted failed exclusion at coranks 4 through 7 is the two-vertex kernel with all $k+1$ lengths equal to two. At that leaf the verifier requires both failure at $1/T_k$ and successful exclusion at the reciprocal of the next threshold. Since $F(0)=1$ and the disks have radius less than one, the root detected corresponds to a finite $q$ different from 0 and 1, hence is a genuine chromatic root. The same change of variables applies to every excluded root. These tests give the interval bounds needed for the induction in §1, proving the theorem once the computation below succeeds.

For a simpler expression for each winning radius, put $p=k+1$. Counting the terminal colors directly gives
$$
 P_{K_{2,p}}(q)=q\left((q-1)^p+(q-1)(q-2)^p\right).
$$
Thus the winning radius is the reciprocal of the smallest modulus of a zero of $(1+w)^p-w$.

## 6. Reproduction

Run the following command in this directory with Python 3.9 or later and its standard library.

```sh
python3 verify.py
```

For a short run ending at corank 4, use `python3 verify.py 4`. The final corank of the full run takes several minutes on a laptop. The expected output is

```text
k kernels nodes direct recip fixed winner
2 1 1 1 0 0 0
3 4 16 9 1 0 0
4 17 125 67 2 1 1
5 118 584 332 18 0 1
6 1198 2768 1892 90 0 1
7 17133 24985 20858 200 0 1
```

The last four columns count leaves certified directly, via reciprocal multiplication, via fixed-length disk exclusion, and as the exceptional graph, respectively. A failed requirement raises an exception. All decisions use integers. See the [research notes](log.md) for cross-checks and scope.

Jacob Damböck initiated the project and authorized autonomous research. OpenAI Codex (GPT-6) and collaborating agents performed the mathematical work, programming, writing and checks. See [licensing](LICENSE.md).
