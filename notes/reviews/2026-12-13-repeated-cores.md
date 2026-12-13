# The 32 remaining simple four-and-six cuts

The [replay](2026-12-13-repeated-cores.py) starts with the
[ordered census](../../explore/five-d-cs-costello/order-six/census/graphs_10.json).
On a simple cubic core four vertices meet the complementary six
vertices in two edges precisely when they span five edges. The four
vertices then form a diamond. The other six have eight internal edges
and must be connected. A component of a disconnected side would have
at most two outgoing edges, which in a simple cubic graph requires at
least four vertices. Enumerating the five-edge subsets this way gives
112 labelled graphs. Removing the [69 prior cases](2026-12-13-linked-cores.md)
and [11 parallel closures](2026-12-13-parallel-links.md) leaves 32.

The [receipt](2026-12-13-repeated-cores.json) compares the results with
[the production archive](../../explore/five-d-cs-costello/order-six/links/repeated.json).
The two labels occupy one chain on the left in 22 graphs, on the
right in 13, and on both sides in 3. Two of the 32 have zero colour
at every placement. These are additional geometric checks.

## One scalar for all 22 repeated left sides

Use the [previous normalization](2026-12-13-linked-cores.md#direct-simplex-and-scalar-reduction).
Write $m,l_1,l_2,l_3,l_4$ for the successive left lengths in that
replay and $1>r>s>0$ for the two downstream fractions on the middle
path. Put $\delta=l_1l_4-l_2l_3$. For the left determinant $A$,
two-forest polynomial $F$, normalized voltages $u,w$ and local
angular factors $p,L$, the two triangle cycles give

$$
\begin{aligned}
 A&=m(l_1+l_2+l_3+l_4)+(l_1+l_3)(l_2+l_4),\\
 F&=m(l_1+l_2)(l_3+l_4)+l_1l_2(l_3+l_4)+l_3l_4(l_1+l_2),\\
 p&=u=m\delta(r-s)/F,\qquad L=x=cbg-au,\\
 w&=-\big(m l_1l_3 + m l_2l_3+l_1l_2l_3+l_1l_3l_4+m\delta s\big)/F.
\end{aligned}
$$

Here $a,b$ are the left and right scale shares, $g,h$ are the two
normalized right voltages, and $c,d$ are the balanced source coordinates
in the frame $(1,0),(-1,1),(c,d),(-c,-1-d)$. Thus the two left brackets
in the previous integrand become $3cbgu$ and $3(2au+3cbg)u$.
Every left monomial remaining is $u^iw^j$ with $i\ge1$, $i+j\le3$.

For these monomials let brackets denote the projective integral with
left measure $m^2 A^{-7/2}$ in the five lengths and $dr\,ds$ on the
triangle. The factor $m^2$ is the Jacobian of the three original
lengths $m(1-r),m(r-s),ms$. Two measure-preserving substitutions
give

$$
\begin{aligned}
 (l_1,l_2,l_3,l_4,r,s)&\mapsto(l_3,l_4,l_1,l_2,1-s,1-r)
       &&\Longrightarrow (u,w)\mapsto(-u,w-u),\\
 (l_1,l_2,l_3,l_4,r,s)&\mapsto(l_2,l_1,l_4,l_3,r,s)
       &&\Longrightarrow (u,w)\mapsto(-u,-1-w).
\end{aligned}
$$

Consequently
$$
 \langle u\rangle=\langle u^3\rangle=0,\quad
 2\langle uw\rangle=\langle u^2\rangle,\quad
 2\langle u^2w\rangle=2\langle uw^2\rangle=-\langle u^2\rangle.
$$
In particular the second equation follows by averaging $uw$ with
$-u(w-u)$. The last two follow by averaging $u^2w$ and $uw^2$ with
their second reflections.

The fraction integral of $(r-s)^2$ is $1/12$. Completing the tetrahedron
with closing index $7/2$ at pole $11/2$ gives three rows for the five
other powers, $(5,3,1,1,3),(5,2,2,2,2),(5,1,3,3,1)$, with weights
$1,-2,1$ before division by $12\,\mathrm B(2,7/2)$. The
[position-space tetrahedron](../../explore/circuit-general/cores/odd_three_point.py)
gives

$$
 \langle u^2\rangle
 = \frac{187\pi}{1350}-\frac{\pi^3}{72}
 = \frac{21}{16}\left(\frac{1496\pi}{14175}-\frac{2\pi^3}{189}\right).
$$

For the right determinant $B$, two-forest polynomial $G$ and local
denominator power $\lambda$, write
$L_{ij}=(B^{2-\lambda}/G)[x^iy^j]L_B(x,y)$ and $S=Q_B/G^2$.
The scale simplex weights in the previous review now give the following
factor before integrating the right measure $G^{1/2}B^{-4}$ with its
path Jacobians and inserting the graph orientation.

$$
\begin{aligned}
 \frac{c^3\langle u^2\rangle}{3465}
 \big[&-44S-22gL_{10}-8gL_{11}+6ghL_{11}+12g^2L_{20}\\
 &+(c+2d)(11gL_{01}+8gL_{02}-6ghL_{02}-3g^2L_{11})\big].
\end{aligned}
$$

The replay verifies the thirteen rational weights of these nine moments
directly from the two-scale formula. In particular the $c^4$ coefficient
equals half the $c^3d$ coefficient before any right integration.

## Right sides and original signs

For the other ten placements the earlier square-fraction
integration applies. On any repeated right chain of total length $T$
the new replay sets $s=v$ and $r=v+(1-v)u$ on the unit square.
Here $u,v$ are integration variables local to that chain. The positive
volume factor is $T^2(1-v)$. Both crossing numerators and
the socket polynomial are evaluated with the same fractions.
The [earlier scalar method](2026-12-13-linked-cores.md#direct-simplex-and-scalar-reduction)
integrates the uncombined socket and crossing terms. This uses the
same three-point period formula and shares the supplied local
polynomials. The right-side contractions, degree reduction on the
left and combination of the two shapes are independent of the
production scalar tables. Every base monomial passes the proper
edge-subset inequalities. Each lift adds at least the subset cycle
rank in its resistance powers.

The incidence test retains all nineteen segments. Within each side
the first segment of each path precedes its remaining segments, which
keep path order. This permutation includes the two downstream share
columns in order since $(m,r,s)\mapsto(m(1-r),m(r-s),ms)$ has
positive determinant. The independently oriented cycle and incidence
determinant agrees with the full original exterior computation in two
nonzero rational charts for every graph, including both controls.

Graph 2254 has the involution $(1\,2)(5\,6)(7\,8)$ fixing all four
sources. It reverses two edge orientations and has odd vertex sign.
The permutation of the resistance columns cancels the same
permutation in the cycle orientation, leaving the vertex sign times
the reversal sign. The integrated source polynomial therefore vanishes
identically. Graph 447 has a nonzero geometric polynomial. The direct
trace expansion gives zero at all placements on both graphs.

## Totals

The trace expansion follows all $32\cdot2^{14}$ orientation choices.
The 187 source monomials and 768 placements agree exactly.
The optional residual stream test uses the original 126 representatives
with 274 stored coefficients. All 30 nonzero-colour targets are removed.
The [rational interval check](2026-12-13-linked-cores.py) gives
negative values of the new subtotal at ranks $1,17$, positive values
at ranks $2,16$ and coefficient signs $-,+,+,-$ in ascending powers
of rank squared. Descartes' rule gives only two positive roots, hence
the subtotal is positive exactly for integer ranks 2 through 16.
All four coefficients of the cumulative finite subtotal are strictly
negative. This subtotal still excludes unevaluated sectors.

Run from the repository root with the same Python environment as
the linked-core replay.

~~~sh
python -B notes/reviews/2026-12-13-repeated-cores.py | cmp - notes/reviews/2026-12-13-repeated-cores.json
~~~

The optional argument `--stream` accepts the residual file after the
69 earlier cuts and checks both input and residual hashes.
