# Corank eight, including subdivisions of arbitrary length

**Theorem.** Among all finite loopless graphs of corank eight, the maximum distance of a chromatic root from 1 is attained precisely by graphs with $K_{2,9}$ as a block. Its radius satisfies
$$
             26/7\le \rho(K_{2,9})<4.
$$
Every other graph of this corank has radius strictly less than $26/7$.

We use the [reductions and polynomial certificate](README.md) at the preceding coranks. In particular every graph of smaller corank has radius less than $100/27<26/7$. The new separating radius is $26/7$. The proof uses two fast tests to dispose of most kernels **without splitting any length variable**, then the same integer verifier as before. No floating-point root estimates enter the decision.

## The cost of the nonempty supports

Let $G$ now denote a kernel with edge weights given by the lower lengths $L_e$ in §1 of the README. For the recursion below we allow loops, isolated vertices, disconnected graphs and arbitrary positive integer lengths. Use the polynomials $h_A$ in §3 there and put
$$
 \nu(A)=|A|-|V|+c(A),\quad L(A)=\sum_{e\in A}L_e,\qquad
 M_r(G)=\sum_{\varnothing\ne A\subseteq E} r^{L(A)} |h_A(1-1/r)|.
$$
Here $r>0$. We claim that this is exactly the sum of the coefficient norms of the nonempty terms at the initial node in §4. Indeed
$$
                   (-1)^{\nu(A)}h_A(1-t)
$$
has nonnegative coefficients. For the empty support this is 1. A bridge of the support gives zero by cancellation. A loop gives a factor $-t$ before the sign correction. For a nonloop $e$ not a bridge of the support, the subset formula split according to whether the subset contains $e$ gives
$$
                    h_A=h_{A/e}-h_{A-e}.
$$
Contraction preserves nullity and deletion reduces it by one. The two absolute contributions therefore add. This proves the claim by induction since $L(A)\ge\nu(A)$.

In particular $M_r$ is nondecreasing in $r$. If $M_r(G)<1$, the constant term 1 dominates at all $|w|\le r$ and all lengths above or equal to their lower bounds. Our target is $r=7/26$.

## An inexpensive upper bound

We abbreviate $M_r$ to $M$. A leaf edge can be deleted because it can occur only in supports containing a bridge. At a loopless degree-two vertex suppress the two edges, adding their lengths and allowing a loop. A support containing just one of these edges vanishes. For a support using both, contracting the first gives the new support and the deletion term is zero because the second edge then ends in a leaf. Thus suppression preserves $M$.

For a loop of length $l$ the exact recursion is
$$
               M(G)=x+(1+x) M(G-e),\qquad x=r^{l-1}.
$$
For a nonloop of length $l$ we have
$$
 M(G)\ \le\ M(G-e)+r^l\big(M(G-e)+M(G/e)\big).
$$
Indeed, the singleton $\{e\}$ vanishes. Each larger support containing $e$ maps to a nonempty subset of the other edges. Bound its two deletion and contraction terms separately, keeping all other lengths. This also covers a bridge in that support, for which the estimate may be loose. An edgeless graph has cost zero.

[bound.cpp](bound.cpp) applies this recursion at the slightly larger $r=27/100$. Every operation on a bound is monotone. Products, including the successive powers of $r$, round upward to multiples of $2^{-36}$. Only a strict upper bound below 1 discards a kernel.

## A sharper subset calculation

[mobius.cpp](mobius.cpp) uses $a=7,b=26$, so $r=a/b$. Initialize one integer per edge subset $B$ to
$$
             a^8(1-b/a)^{\nu(B)}.
$$
The nullity counts edges whose endpoints are already connected as we add the selected edges one at a time. The program undoes each union on returning from its branch. For each bit in succession, subtract the value at each mask without the bit from the value at the same mask with the bit. Expanding this product of differences gives $a^8h_A(1-b/a)$ at mask $A$. Sum the absolute values for nonempty masks, each multiplied by the corresponding $r^{L(A)}$ rounded up recursively in units of $2^{-58}$. Compare in integer units to $a^8 2^{58}$. Again equality or excess leaves the kernel for the next stage.

## Enumeration, arithmetic and final test

[generate.cpp](generate.cpp) makes the ear additions of §2, starting with three parallel edges. An edge $ij$ with $i<j$ is encoded as $16i+j$. The first subdivision updates the old slot to one of the two new edges. Choosing that slot again thus makes two points on one original edge. An ordered partition of the vertices is refined by neighbor counts in each cell. On a tie the program tries each vertex in a selected nonsingleton cell as a new singleton and takes the least resulting sorted edge list. All refinements are invariant under relabeling and every final labeling is a permutation. The number of vertices is determined by the edge count and corank.

Here $n\le14$, $m\le21$, and $L(E)\le42$. The four-bit counts in the refinement fit because deleting any vertex leaves a connected graph with at least $n-2$ edges, giving degree at most $k+1$. The upper recursion never increases total length. In units of $2^{-36}$, products after division and ceiling must be below $2^{54}$ or the program aborts. By induction on the edge count a return value is at most $m(2^{54}+2^{36})$. Thus even a sum of two child bounds is below $2^{60}$ and the wide products with at most $2\cdot 2^{36}$ fit in 128 bits. The subset transform uses signed 64-bit entries. At every stage the absolute value is at most $2^{21}19^8<2^{56}$. The powers are initialized by integers at most $2^{58}$ and the multiply-by-seven and rounding addition fit. Each weighted absolute value is below $2^{114}$ and the sum stops as soon as it reaches the comparison threshold, which is below $2^{81}$. These operations fit in unsigned 128 bits.

[eight.py](eight.py) checks that the pipeline completes and passes **every** remaining kernel to [verify.py](verify.py). It sets the two reciprocal thresholds to $7/26$ and $1/4$. The partition, reciprocal multipliers and exact disk tests of §§4–5 apply unchanged. All but one leaf exclude the closed disk. The one exceptional leaf is the two-vertex kernel with nine lengths equal to two. The disk test fails at $7/26$ and succeeds at $1/4$. This proves both inequalities on its radius. Since corank adds over blocks, any other blocks in an equality case are acyclic.

## Reproduction

Run the earlier certificate in the [README](README.md#6-reproduction) as well. For this extension use a C++17 compiler with unsigned 128-bit integers and the trailing-zero builtin, such as Clang or GCC, and Python 3.9 or later with its standard library. In the repository root run

~~~sh
c++ -O3 -std=c++17 generate.cpp -o generate
c++ -O3 -std=c++17 bound.cpp -o bound
c++ -O3 -std=c++17 mobius.cpp -o mobius
python3 eight.py 4
~~~

The argument is the number of Python workers. One suffices. The stage counts include the original enumeration and the numbers left for the second and third tests. The last two lines describe the third test alone.

~~~text
stages 311757 45733 7070
nodes direct recip fixed winner
38090 22187 392 0 1
~~~

Thus the two fast tests certify 266,024 and 38,663 kernels respectively. The final 7,070 binary trees have 22,580 leaves and 15,510 internal nodes.
