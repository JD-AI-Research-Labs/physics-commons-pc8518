# Corank nine via edge contributions

**Theorem.** A loopless graph of corank nine attains the largest distance of a chromatic zero from 1 exactly when it has $K_{2,10}$ as a block. This graph has radius at least 4 and less than $17/4$. Every other cyclic structure at this corank has radius strictly less than 4.

We use the [reductions and length certificates](README.md) together with the [corank-eight theorem](eight.md). In particular all lower coranks have radius strictly less than 4. The separating radius here is 4, so set $r=1/4$. The new ingredients save work in the two most expensive stages. We propagate a separate upper bound for the supports using each edge, and use just the leading coefficient to predict cancellations when one length is fixed.

## 1. Generation and inexpensive test

Use the ear generator of [corank eight](eight.md) for one more step. Now $n\le16$, $m\le24$, $\deg v\le10$, $L(E)\le48$. The vertex coding, arrays and four-bit cell counts still suffice. Run [bound.cpp](bound.cpp) with the corank-nine flag, using $r=1/4$ this time. The same proof applies with the updated counts. The sum of two child bounds in units of $2^{-36}$ is at most $48(2^{54}+2^{36})<2^{60}$.

## 2. Restricting which terms can contribute

For a graph with positive edge lengths keep the upper bound on $M=M_r$ from [the previous proof](eight.md), and additionally upper bounds for
$$
     M_f(G)=\sum_{A\ni f} r^{L(A)} |h_A(1-1/r)|,\qquad f\in E.
$$
We describe [active.cpp](active.cpp). The recursion starts at zero on an empty graph. A deleted leaf edge has contribution zero. In a suppression the two old edges each inherit the contribution of the replacement. For a loop $e$ put $x=r^{L_e-1}$. Its contribution is $x(1+M(G-e))$ and all other contributions from the deletion are multiplied by $1+x$. These rules hold term by term.

When none of these reductions applies choose a nonloop $e=uv$, and set $D=G-e$, $C=G/e$. Identify their edge sets by the original edge indices. In particular retain the original incidence sets $I_u,I_v$ of $D$ even when working with $C$. Define
$$
 \begin{aligned}
 a&=\min\left(M(D),\tfrac12\sum_{f\in I_u}M_f(D),
                         \tfrac12\sum_{f\in I_v}M_f(D)\right),\\
 b&=\min\left(M(C),\sum_{f\in I_u}M_f(C),
                         \sum_{f\in I_v}M_f(C)\right).
 \end{aligned}
$$
With $x=r^{L_e}$ the bounds are
$$
 \begin{aligned}
 M_e(G)&\le x(a+b),\qquad M(G)=M(D)+M_e(G),\\
 M_f(G)&\le M_f(D)+x\{\min(M_f(D),a)+\min(M_f(C),b)\},\quad f\ne e.
 \end{aligned}
$$

Indeed $e$ must lie on a cycle of any contributing support $A$ containing it. So $B=A-e$ connects $u,v$ and in particular meets both $I_u$ and $I_v$. The deletion and contraction terms bound its contribution as before. The contraction term can use only supports meeting both sets, so $b$ bounds their sum. For the deletion term to be nonzero, $B$ itself must have no bridge. Therefore it has degree at least **two** at both endpoints. Summing the incident contributions counts each such support at least twice, proving the bound by $a$. Restricting either sum further to $B$ containing $f$ proves the final inequality.

These formulas are monotone in all child bounds. The code uses integer units of $2^{-42}$. Round the halved incident sum upward, and round each multiplication by $4^{-l}$ upward by shifting a positive integer minus one and adding one back. A positive integer below $2^{64}$ contributes just one unit after scaling and ceiling if $l\ge32$. A return value for the total must be below $2^{56}$ or execution aborts, and by induction on the formulas the individual bounds never exceed the total. Before this check a parent sum is below $2^{58}$. The incident sums use fewer than 24 child values each, well within 64 bits even with the added rounding unit. Only a strict bound below one on the total certifies a kernel.

## 3. Testing a split without constructing the polynomials

[single.cpp](single.cpp) first uses the subset transform from [corank eight](eight.md) with initial values $(-3)^{\nu(A)}$. Its largest intermediate absolute value is at most $2^{24}3^9<2^{39}$. Compute $M$ and all $M_e$ at the initial lengths exactly, with integer denominator $4^{48}=2^{96}$. If one term alone would have weight at least two the code simply defers the kernel before shifting. Otherwise every scaled term is below $2^{97}$, leaving room even for a sum over $2^{24}$ masks using 128 bits.

As before $M<1$ suffices. For each edge $e$ with $L_e=1$, consider fixing $s_e=1$. The grouped polynomial at $B=A-e$ combines the terms of $A$ and $B$. Suppose both $h_A$ and $h_B$ are nonzero. Since $A$ has no bridge, $\nu(A)=\nu(B)+1$. For any bridgeless support $U$, only the full subset in the formula for $h_U$ has nullity $\nu(U)$, since deleting even one edge reduces it. Hence $h_U(1-t)$ has leading coefficient $(-1)^{\nu(U)}$. Thus the lowest powers of $w$ in our two terms coincide, and their coefficients $+1,-1$ cancel. Both supports are nonempty because a lone nonloop has zero polynomial.

The resulting saving in the coefficient norm is at least
$$
   C_e=2\sum_{\substack{A\ni e\\ h_A h_{A-e}\ne0}}r^{L(A)-\nu(A)}
$$
by the triangle inequality for all remaining coefficients. Nonzero evaluations at $-3$ detect nonzero polynomials by the coefficient signs proved earlier. The summands before the factor two are at most the corresponding masses. Set $C_e=0$ at other edges. When $s_e\ge L_e+1$, every contribution using $e$ is multiplied in norm by at most $r$. So a sufficient pair of tests on a single edge is
$$
                  M<1+C_e,\qquad 4M<4+3M_e.
$$
This handles both branches without losing the independence of the other lengths. The comparisons and scaled savings still fit in 128 bits, by the preceding bounds.

## 4. Final verification

[polys.cpp](polys.cpp) initializes its rows to the coefficients of $(1-t)^{\nu(A)}$ and performs subset inversion simultaneously on all ten entries. Even a partial difference has absolute value at most
$$
                    2^{24}\binom94=2\,113\,929\,216<2^{31}.
$$
Thus the signed 32-bit entries are sufficient. This gives the same integer polynomials as the cycle-space construction of [verify.py](verify.py). Each nonzero row is written as an edge mask followed by the coefficients in increasing order.

[nine.py](nine.py) uses these rows in the original length splitting proof with the thresholds $4$ and $17/4$. The check for a closed disk still uses integer Schur steps. Each subprocess must finish successfully.

The only exceptional leaf has two vertices and ten paths all of length two. For this graph the disk test fails at $1/4$ and succeeds at $4/17$. Equivalently, test $(1+w)^{10}-w$ in the reciprocal variable. Thus this leaf attains a radius in $[4,17/4)$, and all other leaves give radii below 4. Together with the lower coranks and the block reduction this proves the theorem.

## 5. Reproduction

Run the earlier certificates through [corank eight](eight.md#reproduction) as well. Use Python 3.11 with the standard library and a C++17 compiler supporting unsigned 128-bit arithmetic and the trailing-zero builtin, such as Clang or GCC. In the repository root run

~~~sh
c++ -O3 -std=c++17 generate.cpp -o generate
c++ -O3 -std=c++17 -DCORANK_NINE bound.cpp -o bound9
c++ -O3 -std=c++17 active.cpp -o active
c++ -O3 -std=c++17 single.cpp -o single
c++ -O3 -std=c++17 polys.cpp -o polys
python3.11 -B nine.py 3
~~~

The last argument gives the number of Python workers for the last stage. Use 1 to reduce peak memory. Allow space for several hundred MB of temporary files and the kernel generator's in-memory set. The largest polynomial table has $2^{24}$ rows of ten signed 32-bit integers per worker. The following lines give the four stage sizes and the final-stage tree counts, omitting progress reports.

~~~text
stages 6803203 660436 263060 22392
nodes direct recip fixed winner
163414 91560 1342 0 1
~~~

The first three tests therefore remove 6,142,767, 397,376 and 240,668 kernels. The remaining 22,392 binary trees have 92,903 leaves and 70,511 internal nodes.
