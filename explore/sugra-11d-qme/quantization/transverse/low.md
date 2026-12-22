# Allowing transverse vectors on the eight planar momenta

Keep the [eleven corrections for arbitrary high tangent vectors](../../curvature-coupling/fourth-order/rank-four/tangent.md). The same correction solves the fourth-order equation when **three or more** of the low slots carry planar Hamiltonians and every remaining vector, low or high, is an arbitrary transverse vector in the four tangent directions. This uses the same eight planar momenta, unrestricted shifts at the other four, and seven vectors and five ordinary potentials in total. No new correction is needed.

Let $U,V$ be the first and second vector planes. Write the low momenta as $x_i\in U^*$ and the high ones as $l_j+k_j+h_je$ with $l_j\in U^*$ and $k_j\in V^*$. Denote by $Z$ the residual after the previous eleven corrections. Thus $Z$ is zero on rank at most four, and on this family whenever every low vector is the planar Hamiltonian $u_x=(x_1,-x_0)$ or a multiple. Its seven-tangent response is exactly its first transverse derivative, so use the exterior form $Z_1$ of [the first-derivative calculation](normal.md). In particular, it is killed by exterior multiplication by each row of the sum of the tangent variables, and by contraction with the common bivector shifts.

At first set $l_j=0$ and impose separate balance. Use the following vectors in their respective exterior slots.

* $H_i$ is the low Hamiltonian $u_{x_i}$ and $Y_i(y)$ is a low vector $y\in V$.
* $U_j(v)$ is a high vector $v\in U$ and $K_j$ is the high Hamiltonian $u_{k_j}$.

An argument in a given slot is an element of the direct sum of transverse spaces in the exterior calculation. Two arguments in one slot mean an exterior coefficient there. In particular arguments at different slots are always ordered with their exterior signs. Write $H_I$ for the ordered list at low positions $I$. All arguments use generic nonzero low momenta and pairwise independent $k_j$, with polynomial continuation at the end.

## One low vector in the second plane

We first show vanishing on the two kinds of tests
$$
 (H_I,Y_m(y),K_a,K_b),\quad |I|=4,\qquad
 (H_I,U_j(v),Y_m(y),K_a,K_b),\quad |I|=3 ,
$$
where all positions are distinct. In either value divide by $[k_a,k_b]=\det(K_a,K_b)$. The quotient is independent of $a,b$ among high positions not used by $U_j(v)$. Indeed wedge with each row of the sum in $V$, using a third high Hamiltonian. Removing the marked $Y_m$ gives a known zero, so the other three terms are the unique signed relation between the three high Hamiltonians. Denote the two quotients by $F_{I;m}(y)$ and $G_{j,I;m}(v,y)$, respectively.

Let $r$ count low Hamiltonians and $s$ high first-plane vectors. The first-plane degree in these tests is $12+2r+s$, equal to its minimum $16+r$ since $r+s=4$. Each low Hamiltonian is cubic and every other low slot is quadratic. There is no relation from balance on these minimum polynomials by the two-variable ideal resolution in the [planar insertion calculation](../../curvature-coupling/fourth-order/rank-four/planar.md). Write $V_d$ for binary forms of degree $d$. For $F$ the low invariant space is
$$
 \Lambda^4 V_3\otimes V_2\otimes\operatorname{Sym}^3 V_2 .
$$
Its scalar line uses the determinant of four cubics and the matching of the four quadratics, since $\operatorname{Sym}^3 V_2=V_6\oplus V_2$. In particular $F_{I;m}(y)$ is independent of $m\notin I$. Write it as $F_I(y)$.

Next $G_{j,I;m}$ is independent of $j$. In fact a difference between two choices belongs in the $V_1$ part of
$$
 \Lambda^3 V_3\otimes V_2\otimes\operatorname{Sym}^4 V_2
$$
by linearity in $v$. Both of the following pairs of multiplication operators kill the difference. Use $b_0,\ldots,b_3$ for alternating cubic generators, and $y_0,y_1,y_2$ and $a_0,a_1,a_2$ for the marked and ordinary quadratic generators, in order of increasing second exponent. Each pair has shifts $\epsilon=0,1$.
$$
 \sum_{\substack{0\le i\le2\\\mathrm{quadratic\ monomials}}}
 b_{i+\epsilon}\partial_{a_i},
 \qquad
 \sum_{\substack{0\le i\le2\\\mathrm{quadratic\ monomials}}}
 b_{i+\epsilon}\partial_{y_i}.
$$

For the first pair wedge with a row of the sum in $U$ on four low Hamiltonians, $U_j(v),Y_m(y),K_a,K_b$. The term removing $U_j(v)$ is the same $F$ for each $j$ after division, so cancels. For the second pair start with four low Hamiltonians and $U_j(v),K_a,K_b$, where the response is known to vanish. Apply the simultaneous shear of tangent vectors $(v,y)\mapsto(v,y+C v)$, $C:U\to V$, and its inverse transpose on momenta. The high slots acquire allowed shifts $l_i=-k_i C$ and transverse high polarizations. Keeping these changed high slots but restoring the original low Hamiltonians also gives zero by the solved shifted family. Take the difference to first order in $C$. The remaining terms replace one low Hamiltonian by $Y_i(Cu_{x_i})$, giving the two marked multiplication tests. Both pairs act at minimum degree, where the unbalanced computation applies.

At weight one the space has dimension 26. In the [binary replay](low.py) the raising operator alone and with the first, second or both pairs has ranks $23,25,24,26$ modulo $127$. The last full rank excludes the highest vector of any surviving $V_1$. This proves the asserted independence of $j$. The same independence holds if $m$ coincides with a Hamiltonian position in $G$. In fact insertion of $\sum_i H_i$ gives zero by the bivector supported on $U$, so the coincident term is determined by the distinct terms.

## Two arguments in one high slot

With no low $Y$ arguments, the two rows of the tangent sum in $V$ involve only $K_a$. For any five first-plane arguments $R'$ write
$$
 Z_1(R',K_a,K_b)=[k_a,k_b]\,C(R').
$$
Here $C$ is an exterior five-form on the first-plane arguments. This factorization follows from wedging with both independent rows in $V$. It holds also when $K_a$ or $K_b$ shares a slot with a first-plane argument.

For $R'=(H_I,U_j(v),U_t(w))$ with $|I|=3$ and $j\ne t$ one has $C(R')=0$ by choosing the two complementary high slots as $a,b$. We claim the same for $j=t$. Use the mixed bivector given by a map $B:U^*\to V$ and negative transpose $-B^\mathsf T:V^*\to U$. Its contraction with $Z_1$ on $H_I,U_j(v),K_a,K_b$ yields
$$
 \sum_{\substack{m\\\mathrm{low\ slots}}}
 G_{j,I;m}(v,Bx_m)
   = C(H_I,U_j(v),U_j(B^\mathsf T k_j)).
$$
Indeed the other high terms all have distinct first-plane positions, even if a $K$ shares one of them. Inserting the new argument across the two $K$ arguments costs positive sign. The left side is independent of $j$, including the coincident low terms. For two different high labels $j,t$, the two vectors $B^\mathsf T k_j$ and $B^\mathsf T k_t$ can be chosen independently. Hence both sides vanish. This proves the claim.

## A shear of the ordinary potential

Apply $e\mapsto e+\alpha$ with $\alpha\in V^*$ infinitesimal, fixing the horizontal covectors. The induced vector change is $u\mapsto u-\alpha(u)(e_4)$ on tangent vectors. The higher-order change in the horizontal momentum list makes no contribution to the first transverse derivative, since the entire zeroth coefficient is identically zero. The same argument makes the moving-frame changes immaterial.

Use the input $H_I,K_a,K_b$ with $|I|=3$, all other slots ordinary. Changing a high ordinary potential to $\alpha$ gives a pair of first-plane arguments in that high slot. Changing $K_a$ or $K_b$ to the normal vector gives two first-plane arguments and the high Hamiltonian in the same slot. Both vanish by the preceding claim. Low Hamiltonians are unchanged.

On a low ordinary slot $i$ the variation gives the pair $H_i,Y_i(y)$, where $y=(-\alpha_3,\alpha_2)$ in second-plane coordinates. Indeed in the transverse basis $H_i,(e_2),(e_3)$ the exterior volume factor in the coefficient identification is one, since $\det(n_i,H_i)=-1$ when $x_i(n_i)=1$. The degree-two assignment in that identification gives the indicated pair. Only the common sign matters here.

For each $i\notin I$ the coincident value after division by $[k_a,k_b]$ is
$$
 -\sum_{\substack{t\notin I,\ t\ne i\\\mathrm{low\ slots}}} F_{I,t}(y)
$$
by insertion of $\sum_t H_t$. In this formula $F_{I,t}$ uses the fourth Hamiltonian at $t$. Summing over all five possible $i$ gives
$$
 -4\sum_{\substack{t\notin I\\\mathrm{low\ slots}}} F_{I,t}(y)=0 .
$$
The insertion is nonzero on the unique binary scalar. For the low momenta
$$
 (1,0),(0,2),(1,1),(1,0),(0,1),(1,0),(0,1),(-4,-5)
$$
with the first three Hamiltonians, its five terms for the cubic determinant times the unsigned quadratic matching are $0,0,0,0,-320$. Thus $F=0$. Now the two multiplication pairs above kill each $G_j$ itself, so $G_j=0$ as well.

## The remaining tangent choices

At nonzero shifts use the high spanning vectors $(v_j,-l_j(v_j)n_j)$ with $k_j(n_j)=1$, and pure high Hamiltonians. Low vectors are linear combinations of $H_i$ and $Y_i(y)$. Count $r$ low Hamiltonians and $s$ high spanning vectors. The first-plane degree is still $12+2r+s$ and the minimum is $16+r$, as the second-plane low vectors add no first-plane momentum factor. Work with $r\ge3$.

* At $r+s<4$ the response is zero. At $r+s=4$ the minimum excludes all dependence on $l_j$. The one-$Y$ responses proved above therefore remain zero. For two low $Y$ and one high $K$, wedge with both rows in $V$ after adding a second high $K$. Removing either low $Y$ gives zero, and the two high $K$ directions are independent, so both remaining values vanish. With three low $Y$ add one high $K$ and use the same identity. Here $s\le1$, so the required high positions are available.
* At $r+s=5$ at most two high positions are spanning vectors. With one low $Y$ and one high $K$ add a second high $K$ and use the same two rows. Removing the low $Y$ gives the solved pure-low-Hamiltonian test. Removing a spanning vector gives a solved $r+s=4$ term. The two independent high directions give vanishing. With two low $Y$ add one high $K$.
* At $r+s=6$ only the case with a single low $Y$ is new. Changing any $n_j$ changes the value by an already zero term at $r+s=5$. Take all $n_j=y/k_j(y)$ for the direction of the low $Y$. Every second-plane component now lies on a common line. Wedge with a row annihilating that line after adding, at an ordinary low slot, a second-plane vector outside the line. Only its removal contributes. Finally $r+s=7$ has no low $Y$.

All uses of independent directions are on dense open sets. The same transverse continuation as for the arbitrary high-vector calculation extends the identities to special high momenta. At zero low momentum the positive derivative bounds give zero directly.

~~~sh
python3 -IB low.py | cmp - low.log
~~~
