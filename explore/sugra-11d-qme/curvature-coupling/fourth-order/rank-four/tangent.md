# Arbitrary transverse high vectors

Use the [fourth-order residual $Z$ and ordered Hamiltonian convention](fullrank.md#the-family-and-the-ward-argument). Keep the [eight first-plane momenta](imbalance.md), but now let every high vector be arbitrary in the four tangent directions, with only transversality imposed. Of the twelve slots, seven carry vectors and five carry the ordinary potential $e$. Low vectors remain planar Hamiltonians. The projection of the fourth equation on this entire family is solvable. After the [six corrections](planar.md), four low Hamiltonians give at most three further coefficients and three low Hamiltonians give at most two. The [eleven independent boundaries](#eleven-independent-boundaries) attain the resulting upper bound and preserve the four-plane and puncture conditions.

## Reduction to two second-plane Hamiltonians

Write each high momentum as $p_i=l_i+k_i+h_i e$ and each high tangent vector as $(v_i,y_i)$ in the first and second planes. Thus
$$
 l_i(v_i)+k_i(y_i)=0 .
$$
First take all $l_i$ nonzero, with the $k_i$ pairwise independent. The choices for each vector are spanned by the pure second-plane Hamiltonian $(0,u_{k_i})$ and
$$
 (v_i,-l_i(v_i)n_i),\qquad k_i(n_i)=1 .
$$
There are at least three planar Hamiltonians since there are seven vectors overall.

If all the second-plane vector components lie in one line, the response is zero. Use the $e\wedge a$ Ward test with $a$ annihilating that line, replacing one ordinary slot by a transverse vector on which $a$ is nonzero. A low ordinary slot always exists since there are eight planar waves.

Consequently it suffices to test assignments containing at least two pure high Hamiltonians. Indeed fix first-plane vector components with $l_i(v_i)\ne0$ at every high vector. For a common arbitrary second-plane direction $n$ put
$$
 y_i=-l_i(v_i)n/k_i(n).
$$
The response is zero. Each such choice differs from the displayed spanning vector by a multiple of $(0,u_{k_i})$ whose coefficient has a simple pole exactly at $k_i(n)=0$ on the projective line. Once terms with two or more pure high Hamiltonians vanish, these distinct poles force the terms with exactly one to vanish. The constant term is then zero as well. Continuation gives the identities for all choices of first components. For density, first perturb any zero first-plane vector components within the kernels of their respective $l_i$. Then perturb the $k_i$ generically with sum zero, compensating each transversality condition by a small change of $l_i$ against a nonzero $v_i$. One planar momentum absorbs the total change in the $l_i$, with its Hamiltonian polarization varied accordingly.

## Dependence on the first-plane shifts

Let $r$ count the planar Hamiltonians and $s$ count the high spanning vectors with specified first component, the other high vectors being pure Hamiltonians. With at least two pure high Hamiltonians, $r+s\le5$. The first-plane degree is still $2n+r+(r+s-4)$ with $n=8$. In fact an $l_i(v_i)n_i$ term costs exactly the same as a first-plane vector under the scaling of that plane. One may choose $n_i$ rationally in $k_i$ on a chart and independently of all $l_i$.

Use the shifted balance quotient in [the imbalance argument](imbalance.md#proof). At $r+s=4$ only the minimum planar degree occurs. The response is independent of all $l_i$ and is zero since it vanishes at separate balance. Smaller totals are excluded. At $r+s=5$ it has one excess degree. The term at $l_i=0$ vanishes after ordinary planar balance. It can therefore be written as the two ordinary planar totals multiplying terms at minimum degree. Replacing the totals by minus the sums of the high shifts shows that the response is linear in the $l_i$, with planar coefficients at minimum degree. These coefficients are unique since minimum degree admits no balance relation. The case $r=5$ vanishes by alternation of five binary cubics. Thus only $(r,s)=(4,1),(3,2)$ remain. Changing any $n_i$ adds a response already zero at smaller $s$.

The two high spanning vectors in the last case need not be polynomial in $k_i$ in this frame. When extracting a coefficient independent of $l_i$ at such a vector, one can set $l_i=0$, so there is no denominator. In the four-planar-vector case the intrinsic coefficient at a mixed vector can be computed in charts $k_i(n_i)=1$ with either nonzero component of $k_i$. These charts agree on their overlap. The excluded locus has codimension two in the balanced high coordinates, so this coefficient is also polynomial.

## Four planar Hamiltonians

Use high vector positions $i,a,b$, with a first-plane component $v$ at $i$ and pure Hamiltonians at $a,b$. There is one high ordinary slot $j$. As in [the planar proof](planar.md#the-planar-insertion), the low minimum polynomial is a multiple of $L$, the alternating cubic determinant times the matching of four quadratic slots. The linear shift coefficient is a linear combination of $l_t(v)$ by first-plane invariance.

Apply the $e\wedge a'$ Ward equation with one more pure high Hamiltonian at $j$ and arbitrary second-plane covector $a'$. The term turning the mixed vector to an ordinary form has three remaining pure Hamiltonians and vanishes by the minimum argument. Thus the three choices of high ordinary slot have proportional values with coefficients $[k_a,k_b]$, using the order of the two retained high Hamiltonians. This follows from the unique linear relation of three generic second-plane vectors. Their common quotient is polynomial since these three minors are relatively prime in the ring of balanced coordinates.

The coefficient of $l_t(v)$ for $t\ne i$ vanishes by taking $t$ as the high ordinary slot and using [the imbalance result](imbalance.md). Hence the response in the given order is
$$
 L\,l_i(v)[k_a,k_b] D_{ijab}\,P(z_i,z_j,z_a,z_b),
$$
where $D_{ijab}$ is the ordered determinant of the triples $i,j,a$ and the $z$ are the [four area coordinates modulo common shifts](planar.md#the-six-high-coefficients). Indeed the same shear in $h$ gives divisibility by this determinant. After it and the displayed area the second-plane degree is twelve. Thus $P$ has degree six in the area coordinates. The common quotient is invariant on permuting $j,a,b$. The determinant is alternating and the degree-six polynomial picks up no overall sign from the signed permutation of the area coordinates. Therefore $P$ is alternating on $j,a,b$. Divide by the Vandermonde of their three area coordinates to leave a symmetric cubic in $z_j-z_i,z_a-z_i,z_b-z_i$. This gives three coefficients.

## Three planar Hamiltonians

Before analyzing $(r,s)=(3,2)$, impose zero also on the three coefficients for $(4,1)$. Use high positions $i,j$ for the spanning vectors with first components $v,w$, and $a,b$ for the two second-plane Hamiltonians. At each shift $l_t$ the response is trilinear in $v,w,u_{l_t}$.

Apply the constant-form equation with $e\wedge c$ for a first-plane covector $c$, starting with four low Hamiltonians and the given four high vectors. The replacement of either high spanning vector gives zero by the four-Hamiltonian condition. Every ordinary wave is killed and so are the two high Hamiltonians. The remaining equation replaces each low Hamiltonian by an ordinary form with its alternating sign and factor $c(u_x)$, for its momentum $x$. At each fixed shift this tests the unbalanced minimum-degree coefficients, by the same absence of minimum-degree balance relations.

For binary forms of degree $d$ write $V_d$. The simultaneous test just described is an equivariant map
$$
 \Lambda^3 V_3\otimes\mathrm{Sym}^5 V_2
 \longrightarrow V_1\otimes\Lambda^4 V_3\otimes\mathrm{Sym}^4 V_2.
$$
It is onto. In the monomial bases denote the four alternating cubic variables by $b_0,\ldots,b_3$ and the three commuting quadratic variables by $y_0,y_1,y_2$. Multiplication of one quadratic by the first or second momentum coordinate gives the two components
$$
 b_0\partial_{y_0}+b_1\partial_{y_1}+b_2\partial_{y_2},
 \qquad
 b_1\partial_{y_0}+b_2\partial_{y_1}+b_3\partial_{y_2}.
$$
The coefficients of $b_1b_2b_3$ and $b_0b_1b_2$ prescribe the two outputs independently by integrating in $y_0$ and $y_2$. In the domain the multiplicities of $V_1,V_3$ are one and two, from
$$
 V_3\otimes(V_{10}\oplus V_6\oplus V_2).
$$
In the target they are one and one, from $V_1\otimes(V_8\oplus V_4\oplus V_0)$. Since $V_1^{\otimes3}=V_3\oplus 2V_1$, the only allowed trilinear coefficient comes from the single $V_3$ in the kernel. It is symmetric in its three arguments, and is determined by setting all three equal.

For a shift in slot $i$ or $j$ the diagonal evaluation is zero by [the imbalance argument](imbalance.md), since $l_t(u_{l_t})=0$. For a shift in slot $a$, denote the common first-plane polynomial on the diagonal by $K$ and its high coefficient by $H_{ij;a|b}$. Thus set $v=w=u_{l_a}$ to read this multiple of $K$. One can extract the coefficient first with the shift $\lambda l_a$ and fixed $v=w=u_{l_a}$, taking the linear term in $\lambda$. Changing the planar momenta to conserve the list does not affect the already linear coefficient. The shift in slot $b$ is obtained by permuting the two Hamiltonians.

Again $H_{ij;a|b}$ has degree sixteen in $k$ and one in $h$. It vanishes at $[k_a,k_b]=0$ by the common annihilator test. By the same high determinant argument it has the form
$$
 H_{ij;a|b}=D_{ijab}[k_a,k_b]\,
 P(z_i-z_b,z_j-z_b,z_a-z_b)
$$
with $P$ homogeneous of degree six. Swapping $i,j$ negates the response and $D_{ijab}$, so $P$ is symmetric in the first two entries.

For the remaining symmetry take the $e^2\wedge e^3$ equation starting with two low Hamiltonians, the given four high vectors and all remaining slots ordinary. The two high first-plane vectors are killed. The replacement at $a$ uses $k_a\equiv-\lambda l_a-h_a e$ modulo the shifted momentum. At $b$ only the ordinary potential occurs. All ordinary five-vector terms vanish. Thus the coefficient of $\lambda$ in the planar insertion is, up to the common sign, the response on the unshifted list with two low Hamiltonians, high vectors $v,v,u_{k_b}$ at $i,j,b$ in that order and potential $l_a$ at $a$. Write $G_{ij;a|b}$ for this last response. In particular
$$
 G_{ij;a|b}=\pm (IK)H_{ij;a|b}
$$
with the same sign at every ordered choice. Here the insertion $I$ is injective on the minimum-degree three-vector polynomials after balance by the [insertion homology](planar.md#the-planar-insertion), since an incoming term would need one more degree.

Now take the $e\wedge k_b$ equation on the unshifted list with the two low Hamiltonians, high vectors $v,u_{k_b}$ at $i,b$ and the same first-plane potential $l_a$ in both $j,a$. The only nonzero replacements make a first-plane vector $v$ in one of these two form slots. Their coefficients have the same overall sign since either new vector moves past the same three vectors into the prescribed order. This gives
$$
 [k_b,k_j]G_{ij;a|b}+[k_b,k_a]G_{ia;j|b}=0 .
$$
Since $D_{iajb}=-D_{ijab}$, substitution proves symmetry between the last two arguments of $P$ as well.

When the full momentum in slot $i$ tends to zero, its two-derivative condition requires an extra zero beyond the first power furnished by $D_{ijab}$. When the full momentum in slot $b$ tends to zero, its Hamiltonian polarization adds one power to the two required derivatives. The determinant and $[k_a,k_b]$ then provide two powers. Balancing by a different high slot gives, respectively,
$$
 P(1,0,0)=P(1,1,1)=0.
$$
The symmetric sextics in three variables have dimension seven by the seven partitions of six with at most three parts. These two conditions are independent, as seen on the sixth power of the sum and the square of the product. This leaves at most five coefficients.

## Two identities on the four high slots

Write
$$
 P_b=P(z_i-z_b,z_j-z_b,z_a-z_b),
 \qquad \{i,j,a,b\}=\{0,1,2,3\} .
$$
We prove
$$
 \sum_{\substack{0\le b\le3\\\text{high slots}}}P_b=0,
 \qquad
 \sum_{\substack{0\le b\le3\\\text{high slots}}}z_b P_b=0.                 \tag{1}
$$
Use only the unshifted lists $l_j=0$ in the calculation of $G$ above, so the two planes balance separately. Fix a first-plane covector $\ell$ and put $v=u_\ell$. At high position $j$ identify the four tests
$$
 \text{potential }e,\quad v,\quad u_{k_j},\quad \text{potential }\ell
 \qquad\text{with}\qquad
 1,\quad\eta_j,\quad\rho_j,\quad\eta_j\rho_j
$$
in an exterior algebra. This respects the odd parity of vectors and the even parity of potentials. For a second-plane covector $c$ put $\lambda_j(c)=c(u_{k_j})$. The [odd action on tests](../../third-order/constant-forms/ward.md#1-equations-on-the-seven-input-symbol) is $D_f X=-\iota_X f$, $D_f\gamma=(f\wedge p_j\wedge\gamma)^\sharp$ on a vector and a potential respectively. At this position,
$$
 D_{e\wedge c}=\lambda_j(c)\partial_{\rho_j},\qquad
 D_{\ell\wedge c}=\lambda_j(c)\,\eta_j\wedge,\qquad
 D_{e^2\wedge e^3}=h_j\partial_{\rho_j}.
$$
For example the last operator sends $u_{k_j}$ to $-k_j\equiv h_j e$ modulo the momentum and $\ell$ to $-h_j v$. The middle operator sends $e$ to $\lambda_j(c)v$ and $u_{k_j}$ to $\lambda_j(c)\ell$.

Fix two low Hamiltonians and six ordinary low waves. On dual exterior forms the two $e\wedge c$ equations say that wedging with either $\rho$ row $\lambda(e^2),\lambda(e^3)$ gives zero, since their low actions vanish. Thus the part of the high response with three $\eta$ and two $\rho$ factors equals a three-form on the $\eta$ variables times the exterior product of those two $\rho$ rows. Indeed the rows are independent for generic $k$. Their product at positions $a,b$ is $[k_a,k_b]$. Write $D=D_{0123}$. Evaluating the response on $\eta_i\eta_j\eta_a\rho_a\rho_b$ gives exactly $G_{ij;a|b}$, so the three-form at $i,j,a$ has value
$$
 \pm (IK)D\,\operatorname{sgn}(i,j,a,b) P_b,
$$
with a common sign.

Write $D_f^{\rm high}$ and $D_f^{\rm low}$ for the signed sums over the indicated positions. Apply
$$
 Z D^{\rm high}_{e^2\wedge e^3}
   D^{\rm high}_{\ell\wedge e^2}
   D^{\rm high}_{\ell\wedge e^3}
$$
to the same low list and the high monomial $\eta_s\rho_i\rho_j\rho_a$ with $s,i,j,a$ distinct. The rightmost two actions insert the two $\lambda$ rows into the three-form. The leftmost contracts one $\rho$ against $h$ on the test, giving the determinant of $h,\lambda(e^2),\lambda(e^3)$ on $i,j,a$, which is $\pm D$ by balance. With $\delta_s$ the row equal to one at $s$ and zero elsewhere, the result is
$$
 \pm (IK) D^2
    \det\big(\delta_s,\lambda(e^2),\lambda(e^3),(P_b)_{b=0}^3\big).       \tag{2}
$$

The Ward equations give $Z D^{\rm high}_f=-Z D^{\rm low}_f$. Since actions on disjoint positions anticommute, the same product equals
$$
 Z D^{\rm low}_{\ell\wedge e^3}
   D^{\rm low}_{\ell\wedge e^2}
   D^{\rm low}_{e^2\wedge e^3}.
$$
The high tests now stay at $v$ and three second-plane Hamiltonians. The first low replacement makes a third planar Hamiltonian. Each of the next two can turn a planar Hamiltonian at $x$ into a marked second-plane potential with factor $x(v)$, or turn an ordinary potential into a second-plane vector. The following degrees refer to the resulting response before the factors from the two mixed actions. If it has $w$ forms, $r$ low Hamiltonians and $m$ first-plane potentials, its planar degree is $7+w+2r+1-m$ by scaling, and its minimum is $16+r$.

| Positions of the two mixed actions | $w$ | $r$ | $m$ | Degree | Minimum |
|---|---:|---:|---:|---:|---:|
| Two distinct Hamiltonians | 7 | 1 | 0 | 17 | 17 |
| A Hamiltonian and an ordinary form | 5 | 2 | 0 | 17 | 18 |
| Two distinct ordinary forms | 3 | 3 | 0 | 17 | 19 |
| Twice on one Hamiltonian, giving a normal vector | 5 | 2 | 0 | 17 | 18 |
| Twice on one ordinary form, giving a first-plane potential | 5 | 3 | 1 | 18 | 19 |

Only the first row can contribute. On two distinct Hamiltonians the two possible assignments have opposite signs and the same product of $x(v)$ factors. Let $M(v)$ be the response alternating in the two marked potential labels, with $e^2,e^3$ assigned in the two possible orders and subtracted. Since form positions are even, this also alternates their two momenta. At the minimum, $M(v)$ is linear in the cubic variables $b_0,\ldots,b_3$, of degree five in the ordinary quadratic variables $y_0,y_1,y_2$, with marked factor $\Lambda^2 V_2$.

Use $e\wedge\ell$ on two low Hamiltonians, the two marked potentials and four ordinary low potentials, with the four high tests fixed. It kills $v$ and all three high Hamiltonians. Changing a marked potential gives a second-plane vector, excluded by the second row of the table. The remaining terms express
$$
 Q_\ell M(u_\ell)=0,
$$
where $Q_\ell$ multiplies an ordinary quadratic by $\ell(u_x)$ to give a cubic, as in the two multiplication tests above. This is an identity before balance because the output is at minimum degree.

Use the two choices of $\ell$ giving the multipliers $x_0,x_1$, and denote the respective operators and responses by $Q_0,Q_1$ and $M_0,M_1$. Thus
$$
 Q_0M_0=Q_1M_1=0,\qquad Q_0M_1+Q_1M_0=0.
$$
The first equation for $M_0$ excludes a $b_3$ term and equates cross derivatives of the other three coefficients. Integrating the gradient gives $M_0=Q_0 U_0$ with $U_0$ homogeneous of degree six in $y$. Explicitly, replace each $b_j$ by $y_j$ and divide by six. Likewise $M_1=Q_1 U_1$ by replacing $b_{j+1}$ by $y_j$. Thus $Q_0Q_1(U_1-U_0)=0$. On a polynomial with Hessian entries $H_{ij}$ in $y$, the six coefficients of $Q_0Q_1$ in lexicographic order of $b_i b_j$ for $i<j$ are
$$
 H_{00},\quad H_{01},\quad H_{02},\quad
 H_{11}-H_{02},\quad H_{12},\quad H_{22}.
$$
Hence $U_1=U_0$ by homogeneity. The common $U$ is unique in $M(u_\ell)=Q_\ell U$ and therefore invariant under the first-plane $SL_2$. But
$$
 \Lambda^2 V_2\otimes\mathrm{Sym}^6 V_2
 = V_2\otimes(V_{12}\oplus V_8\oplus V_4\oplus V_0)
$$
has no scalar. This proves $M=0$, so (2) vanishes for every $s$.

The nonzero cubic coefficient $K$ has $IK\ne0$ by the insertion argument above. Thus $(P_b)$ lies in the span of the two $\lambda$ rows. Both have zero sum by high balance and zero $z$-weighted sum by
$$
 [k_1,k_2]k_0+[k_2,k_0]k_1+[k_0,k_1]k_2=0.
$$
This proves (1) for generic high data and thus as polynomial identities.

For the elementary symmetric functions $E_1,E_2,E_3$ of the three arguments, take
$$
 E_1^4 E_2,\quad E_1^2 E_2^2,\quad E_2^3,
 \quad E_1^3 E_3,\quad E_1 E_2 E_3.
$$
Subtract from each its value at $(1,1,1)$ times $E_3^2$. These give a basis of the five allowed sextics. Evaluate the first equation of (1) at $z=(0,0,1,1),(0,0,1,2)$ and the second at $z=(0,0,1,2)$. In that basis the rows are
$$
 \begin{pmatrix}
 64&16&4&0&0\\
 1192&296&68&40&8\\
 1980&528&132&108&24
 \end{pmatrix}.
$$
The first three columns have determinant $12672$. At most two coefficients remain for three low Hamiltonians.

## Eleven independent boundaries

Use the [same exterior evaluator](planar.cpp) on the eight all-form and three two-vector seeds in [the replay](tangent.py). Each two-entry row $(s,t)$ means $p_s(X_0)p_t(X_1)$. The seed weight and occurrence counts are checked as in the [planar calculation](planar.md#six-independent-boundaries-preserving-the-four-plane-solution). Every correction includes a pure five-momentum determinant and is a tenfold product, so the four-plane and puncture conditions are preserved.

The first six tests are unchanged. The next three, in `HIGH4`, use four low Hamiltonians. The first high slot has $l_0=(1,0)$ and tangent components $((k_0)_0,0)$ and $(-1,0)$. Slots one and two carry the pure second-plane Hamiltonians and slot three an ordinary form. The last five, in `HIGH3`, use three low Hamiltonians. The first two high vectors are first-plane coordinate vectors and the other two are second-plane Hamiltonians, with $l_2=(1,0)$. In each shifted test the unspecified shifts vanish, and the last low momentum enforces balance. All high-high fusions still have rank at most four, since the three resulting high projections modulo the first plane sum to zero.

The [integer replay](tangent.log) gives determinant $33$ modulo $127$ on the first eleven rows. Run `python3 -IB tangent.py | cmp - tangent.log` with python-flint and Clang. Thus eleven conditions can be met simultaneously over the rationals. After imposing the first six, the next three independent tests exhaust the four-low-Hamiltonian directions. The last two independent tests exhaust the three-low-Hamiltonian directions by (1). Thus the eleven columns span the full projected response. Subtracting the corresponding eleven corrections from the lift solves the projected equation for all the indicated shifts and transverse high tangent polarizations. This leaves the unrestricted rank-five equation open.

## Independent polynomial checks

The [short replay](tangent_low.py) works directly on the low monomials. Use the cubic and quadratic coefficient labels in order of increasing second exponent. On a diagonal vector $(1,0)$ the coefficient of a trilinear response has first-plane weight three and is killed by raising $x_0\partial_{x_1}$. At weights three and one the two multiplication equations together with raising have ranks $9$ on $10$ columns and $11$ on $11$ columns respectively. For the one-vector marked response at $(1,0)$ use weight one, raising and just $Q_0$. The matrix has rank $32$ on $32$ columns.

For $K$ the [integer log](tangent_low.log) lists three alternating cubic labels, five symmetric quadratic labels and the coefficient of each monomial of the primitive integer kernel vector. Polarize by the full signed sum on the cubic slots and the full unsigned sum on the quadratic slots. At
$$
 (1,0),(0,2),(1,1),(1,0),(0,1),(1,0),(0,1),(-4,-5)
$$
the value of $K$ with the first three slots Hamiltonian is $7680$. The value of $IK$ with the first two Hamiltonian is $-30720$. For the shifted three-Hamiltonian tests replace the last momentum by $(-5,-5)$. Polarizing on $(1,0),(0,1),(0,-1)$ gives $7200$, obtained by taking $-1/3$ times the quadratic coefficient in $t$ on the diagonal vector $(1,t)$. This diagonal is evaluated by replacing $x_0$ by $x_0+t x_1$ at every low momentum.

Finally restrict the last five rows of [the boundary replay](tangent.log) to the kernel of the first nine. The five sextic evaluations including $D_{0123}[k_2,k_3]$ have determinant $92$ modulo $127$. Applying their inverse to these restricted rows gives a rank-two matrix killed by all three rows following (2). Run `python3 -IB tangent_low.py | cmp - tangent_low.log`.

## Full sextic identities

In the five-element basis after the two point subtractions, the kernel of the three displayed rows is spanned by
$$
 \begin{pmatrix}
 27&-172&256&33&0\\
 6&-37&52&0&33
 \end{pmatrix}^{\mathsf T}.
$$
Both columns obey (1) identically. Set $z_3=0$ by common translation. Collect the coefficients of the two polynomials in $z_0,z_1,z_2$ for all five basis elements. The resulting 46 nonzero rows have rank three over the rationals and annihilate these columns.

The [independent expansion](tangent_identity.py) also takes the five-dimensional contractions on the four high tests before identifying them with exterior variables. It then expands the three odd actions for all 24 orders in (2). For the four-low-Hamiltonian channel use the symmetric cubics $E_1^3,E_1E_2,E_3$ in the three differences from $z_i$, multiplied by the Vandermonde and the other high factors above. For the three-low-Hamiltonian channel use the displayed two columns. Omitting the fixed nonzero low factors, the evaluation determinants on the three and first two corresponding rows are $2$ and $4$ modulo $127$. On the kernel of the first nine boundary tests, the final three rows are the following combinations of rows ten and eleven in this field,
$$
 \begin{pmatrix}44&85\\75&40\\27&62\end{pmatrix}.
$$
[Replay](tangent_identity.log) with SymPy and python-flint.

~~~sh
set -eo pipefail
python3 -IB tangent_identity.py | cmp - tangent_identity.log
~~~
