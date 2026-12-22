# One quadratic vector in the four-spinor calculation

At effective gauge degree seventeen, take the no-cycle complex of four ordered Dirac coefficients with any fixed number of **undifferentiated** two- and four-form currents as external factors, counting their gauge degrees in seventeen. The higher resolution quotient of [the three families](tail.md#the-three-families) has no spatial type
$$
                         \rho=(10,9,9,9,7).
$$
This is the type before a divergence-free quadratic vector at determinant nine. Indeed a quadratic vector, after multiplying by one determinant, has type $(3,1,1,1,0)$, complementary to $\rho$ in the rectangle of width ten. The assertion applies to the passive linear coefficient and makes no assumption that nonlinear transport splits on its subquotients.

The previous generator comparison applies with $q=17$. Family $C$ is empty by the inequality $q-18\ge0$ obtained by counting the two heads. On $B$ use joining alone, since insertion lowers the momentum order. The only possible spins are $b=0,1$. Use the [first-head chains and two odd cochains](tail.md#resolving-the-coefficients) on $A,B$. For the extra one-row diagram on $A$ the test one degree earlier now has eighteen first jets. Before the three momentum strips the first two rows must reach $9,7$ respectively by interlacing with $\rho$. With at most two boxes outside these rows the twice-first-head count is at most $18+8+6=32<36$. Thus the same extension of the middle labels and binary degrees is valid.

## Separating the three singleton columns

Let $R$ have basis labels $2,3$. Count all $n$ singleton paths with both ends in $R$, of species $22,23,33$. At each fixed odd cochain degree $j$ filter by $n+b$ on $A$ and by $n$ on $B$. The first-head lowerings can increase $n$ but cannot decrease it. The cap does not use the $R,R$ singletons and cannot create one. The insertion on $A$ increases $n$ by one and lowers $b$ by one. Thus **all three** singleton columns separate on this page. In particular the lowerings on $X_{12},X_{13}$ producing any of these columns have disappeared.

Use $\beta=b,\ q'=17$ on $A$ and $\beta=-1-b,\ q'=18$ on $B$. Apart from the three singleton columns and the passive odd cochain variables, the remaining labels in $R$ have total degree
$$
                       m=18-2\beta+j-2n .
$$
This includes the two even chain factors. The remaining differential is equivariant for $GL(R)$ acting just on these labels: after deleting the lowerings that create $R,R$ singletons, every operation preserves this separated label space. The momentum insertion acts entirely on the other tensor factor. Hence on this remaining complex it suffices to test
$$
               A=\lceil m/2\rceil,\qquad C=\lfloor m/2\rfloor
$$
as the two label counts. Every polynomial irreducible of degree $m$ contains this weight by the two-row string. This test is made before breaking the symmetry between $2$ and $3$. On $B$ at fixed $j$ one may discard the final middle-type projection to bound the cohomology, since it is an ordinary group projection. The degree $m$ stays fixed as the insertion varies $b,n$.

For $A$ at $b\ge2$ at most **one** pair of a momentum and a singleton column needs to be kept. Dually the differential on that tensor factor is
$$
        \sum_{\substack{1\le i\le3\\\text{axes}}} F_i(z)\,p_i\cdot\partial_{X_i}
$$
over the three [orthogonal axes](tail.md#three-independent-momentum-directions). The $X_i$ are independent exterior columns. For each axis fix its total degree in $X_i,p_i$. At positive total degree the ordinary Koszul operator $p_i\cdot\partial_{X_i}$ gives a direct sum of two-term isomorphisms, by the reverse homotopy and linear complete reducibility. Its degree-zero summand consists of constants only. If two or more axes are active, tensor two of these isomorphisms with the binary coefficients. The resulting Koszul complex of the two quadratics has cohomology only in the quotient by them, of Hilbert series $(1+x)^2$, because they have no common projective zero. This computation respects the fixed sum of $b+n$ and the even binary grading. A third axis may be taken afterwards. Thus the binary degree $2b\ge4$ is absent with two or more active axes. The separation used here is a tensor product at fixed total grading and spatial type, so it also applies after the cohomology on the remaining labels. With a single active axis, $n\le5$ and only one momentum strip occurs.

## The remaining labels

Compute the [seven-dimensional skew block](tail.md#the-seven-dimensional-skew-block) at the balanced weight just specified. Take the count $k_3$ of the $1\to3$ chain first, omitting that lowering. The $X_{13}$ column is now a passive exterior column: the $1\to2$ replacement would create $X_{23}$, and the remaining cap and $1\to\tau$ actions on $X_{13}$ strictly raise the cost. For example one can give $X_{13}$ cost zero and each other remaining mark cost equal to its length minus its number of ends in $U=\langle1,2\rangle$. The two active columns $X_{11},X_{12}$ have cost zero. A joining that preserves cost must remove one active column. The $1\to2$ action is the ordinary lowering on this block and on the longer marks. In the two-label string computation $X_{13}$ is a trivial spectator, since it has no partner left in that action.

Let $y$ count $X_{13}$, $V$ count the commuting $3,\tau$ column, $k=k_2+k_3$, and $M$ count marks of length at least two, excluding the ordinary doubletons. Let $W,Z$ count their tail and third-label entries. Write $E$ for their total excess **including** the external current degree. With $d_0$ the ordinary doubleton count minus the $1\to\tau$ chain count, the [weight equations](tail.md#counts-and-ranks) become
$$
\begin{aligned}
 d_0&=q'-16+\beta+k-j-E,& V&=C-k_3-Z-y,\\
 H&=n+y+d_0+M-W-8+\beta-j,& G&=A-k_2+H-5-d_0 .
\end{aligned}
$$
In particular $M\le E$, $W+Z\ge2M-E$, and $L=2M-W-Z$ counts the ordinary $U$ ends on the longer marks. Use $0\le y\le5$. The skew-block weights $\alpha,\gamma$ must satisfy
$$
 \alpha\subseteq\rho,\quad
 \gamma_1\le G\le\gamma_0+L,\qquad
 (-1)^{k_2}(2G-|\gamma|-L)\le0,\qquad
 |2G-|\gamma|-L|\ge\gamma_0-\gamma_1-L
$$
with zero-based colour rows. If both first paired rows are omitted, the same calculation gives $E/2\le q'-16-j$ and $z_1\le-\beta-k+E/2$. Otherwise $d_0\ge0$ and $z_1\le10$. Thus $j\le q'-14+\beta$. On $A$ the condition $m\ge0$ gives $b\le21$ even after extending.

Use three momentum strips at $b=0,1$ on $A$ and on all of $B$. For one strip the first four rows must reach $9,9,9,7$. Necessary bounds are therefore
$$
\begin{array}{rl}
 \alpha_0+\alpha_1+M+E+\min(6,n)+\min(2,y)+V&\ge16
                         \qquad\text{(three strips)},\\
 \alpha_0+\alpha_1+\alpha_2+\alpha_3+M+E+\min(4,n)+\min(4,y)+V&\ge34
                         \qquad\text{(one strip)} .
\end{array}
$$
All longer marked letters and external currents together supply exactly $M+E$ spatial entries. The [integer test](vector.py) has no [survivor](vector.log) on $A$. On $B$ its sole profile, with $b=0$, has
$$
 \begin{gathered}
 j=0,\quad k_2=k_3=1,\quad n=1,\quad E=M=0,\quad y=5,\quad V=3,\\
 H=0,\quad d_0=3,\quad
 \lambda=(3,3,0,0,0,0,0),\quad
 \alpha=(5,5,2,2,2),\quad\gamma=(0,0).
 \end{gathered}
$$

The marked differential kills this profile. The five $X_{13}$ give a determinant, the one $R,R$ singleton contributes one spatial box, and the three commuting $3,\tau$ factors give a horizontal strip of size three. Before momenta the first two rows must reach $9,7$. Starting from $(6,6,3,3,3)$ after the determinant, all three horizontal entries must occupy the first row and the singleton must fill the second. Indeed the second row can gain from a horizontal strip only under a previously extended first row. Equivalently first add the horizontal strip and then the singleton: the second row stays at six until the singleton. This leaves just $(9,7,3,3,3)$.

To compute the [one-box map](../eleven-scalar/#the-first-differential), use the determinant of width ten. The complementary spectator type excluding the three commuting factors must couple by a horizontal three-strip to
$$
                   (8,8,8,5,5),
$$
the complement of $\alpha$. The complement of $(9,7,3,3,3)$ is $(7,7,7,3,1)$. Adding the determinant and one box gives only $(8,8,8,5,2)$ by horizontal interlacing. Thus the highest spectator coefficient of the three commuting factors is the cube in direction five. The fifth and sixth paired rows are equal. Exchanging them adds a box in the first spatial row of the complementary type, so the spatial Pieri operator wedges direction one, with no lower components. The first colour projection from $\gamma=0$ is ordinary multiplication. It changes one tail to the nonzero alternating combination of the two ordinary labels, producing a doubleton in directions one and five, with coefficient three. The two colour contributions form a singlet, so the $k_2=1$ lowest projection retains it. There is no second source to cancel this component. This removes the sole remaining profile and proves the assertion.

Run
~~~sh
python3 -IB vector.py | cmp - vector.log
~~~
