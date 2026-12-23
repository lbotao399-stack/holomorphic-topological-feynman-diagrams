# A scalar normal test in weight nine

Let $\mathfrak s$ be the formal divergence-free vector fields in three variables. Use the Taylor weight $w=j-1$ for a coefficient of order $j$. In the normal sector of the [split restriction](companion.md#restriction-and-residue) the vector $X$ is odd and the second divergence-free field $Y$, defined by the normal two-form $\iota_Y\nu_3$, is even. The differential is
$$
             QX=-[X,X]/2,\qquad QY=-[X,Y].
$$
Use ordinary degree one on each Taylor letter, and let $r$ count $Y$ letters, with negative powers counted with their sign on localizations. Write $v=Y(0)$. We will need
$$
        H^8_{v=0}\big(\mathfrak s\ltimes\Pi\mathfrak s\big)_{w=9,r=0}
           \cong H^8(\mathfrak s)_9=0.                           \tag{1}
$$
The left side uses the three support shifts as part of the degree.

## The puncture

On $v\ne0$ every cohomology class has $w+3r\le0$. Use charts $v_i\ne0$, a local frame $g\in SL_3$ with last column $v$, and write the coordinates in this frame as $(P,Q,t)$. Substitute
$$
 Y=g e_3,\qquad
 X=(dg)g^{-1}y+g\big(x(P,Q)+h(P,Q)\partial_t\big)(g^{-1}y).
$$
Here $x$ ranges over the plane Hamiltonian fields, $h$ over formal functions. The expression in parentheses means the three components of the field. Use de Rham differential on the base and the bracket differential on these fields. The formulas give the two differential identities above, since the fields in parentheses are independent of $t$.

This is a local comparison on the full puncture. Count all vector letters and positive $Y$ jets, with base functions of $v$ in count zero. At fixed $w+r$ the count is bounded. Indeed a positive $Y$ jet costs its order, a vector costs its order minus one, and only the three translations have negative cost. The linear map on the first count step pairs positive $Y$ jets with differentiation of the vector in direction $e_3$. This differentiation is onto in every order. Integrate a divergence-free target in $t$, then cancel the resulting $t$-independent divergence by integrating it in $P$ in the first component. The kernel is exactly the fields displayed above. The linear fields moving $v$ supply the three base differentials. The count comparison therefore proves the assertion.

In the change of frame on an intersection the field in parentheses transforms by a stabilizer change and its connection term. Filter the alternating localization complex by the sum of base form and cover degrees, as in the [moving-frame proof](puncture.md#a-global-moving-frame-calculation). The stabilizer $SL_2\ltimes\mathbb C^2$ is connected and its infinitesimal action on the field cohomology is null by Cartan insertion. Thus the next calculation is base de Rham cohomology with constant coefficients in this field cohomology.

Under the scaling of character $w+3r$, $v$ scales by $\lambda^2$. Use the frame change on the right by $\operatorname{diag}(\lambda^{-1},\lambda^{-1},\lambda^2)$. This gives exactly the required weights on $x$ without any further scaling. A coefficient of order $j$ in $h$ receives weight $j+2$ from the frame instead of $j-1$, so its remaining weight is $-3$. The base action is trivial on de Rham cohomology by Euler contraction. This proves the puncture bound. In particular both puncture degrees adjacent to (1) vanish. Ordinary cochains of $r=0$ contain only $X$, proving the isomorphism.

## Ordinary cochains

First work relative to $\mathfrak{sl}_3$. Separate the translations from the positive fields of order at least two, counted by $h$. At fixed $h\ge3$ the translation differential leaves just the row of three translations, modulo total momentum. Here is the depth argument. A positive slot in momentum $p$ is the part of degrees at least two in the polynomial module of covectors modulo multiples of $p$. This slot has depth at least one at the origin since wedge with $p$ embeds the untruncated quotient into a free module. In the independent momentum blocks depths add. On the total-momentum-zero locus off the joint origin one may eliminate a nonzero slot on which the module is locally free. The three total momenta form a regular sequence there and at the origin by depth at least three along the locus. Alternation and special-linear invariants are exact.

The [character calculation](scalar-normal.py) gives the following dimensions at weight nine. The four middle columns are before the translation differential.

| $h$ | 0 translations | 1 | 2 | 3 | Integrated |
|---:|---:|---:|---:|---:|---:|
| 0, 1, 2 | 0 | 0 | 0 | 0 | 0 |
| 3 | 2 | 4 | 4 | 2 | 0 |
| 4 | 16 | 60 | 78 | 34 | 0 |
| 5 | 53 | 264 | 431 | 234 | 14 |

For order $j$ take the weights of the degree-$j$ monomials minus one component unit vector, for each of the three outputs, then remove the weights of degree $j-1$ by divergence. For $h$ positive letters take the exterior product. The translation weights are the negatives of the three unit vectors. Extract multiplicity of $(3,3,3)$ by the Weyl alternating sum. Positive weights need only run through twelve since at most three translations are present.

For the outgoing test take five vector waves with momenta $p_i$ and polarizations $u_i$, satisfying $\sum_i p_i=0$ and $p_i(u_i)=0$. Alternate the products of five evaluations $p_{a_i}(u_i)$ with four three-momentum determinants, retaining at least two factors of each momentum. These are actual positive symbols with total momentum degree seventeen, as required after the three translations are removed. On six conserving waves fuse $i<j$ into the first slot, in zero-based order, with sign $(-1)^{i+j}$ and wave
$$
        \left(p_i+p_j,\quad p_j(u_i)u_j-p_i(u_j)u_i\right).
$$
The remaining slots retain their order. The linear terms in the differential vanish by invariance and constant transport is a total derivative, as in the [conserving-wave test](../../curvature-coupling/third-order/uniqueness/six.md#seven-wave-test). Consequently a zero integrated output has all these evaluations zero. The [replay](scalar-normal.log) gives rank fourteen on twenty-one tests modulo $1009$. Momenta and polarizations lift integrally by choosing the first five momenta, negating their sum for the last one and taking cross products for the polarizations. The rank is therefore at least fourteen over the rationals. This exhausts the source, so relative cohomology through degree eight vanishes. Taking the linear-field cohomology first gives the same absolute vanishing, proving (1).

## What the scalar test removes

Let a global class have support $f=0$, ordinary degree fifteen and principal weight thirty-five in $E(5|10)$. Forget support except in the normal $v$ by the [finite localization lift](../zero-first/origin.md#the-connecting-map-on-representatives). Restrict to the direct product of the full normal sector above and the independent plane Hamiltonian fields. Retain planar cohomology of degree seven and weight eight. The ambient block scaling of [the split calculation](companion.md#restriction-and-residue) has weight $42$, so the normal Taylor weight satisfies $2w+3\cdot8=42$. The principal weight gives $2w+r+2\cdot8=35$. Thus
$$
                              w=9,\qquad r=1 .
$$
The block character may be selected before restriction by the Cartan identity for the determinant-one block torus.

Put $L=\operatorname{diag}(1,0,1)$ on the three normal variables. The odd derivation $H_0Y=[Ly,X]$, $H_0X=0$ commutes in the graded sense with the differential, by the derivation identity for $[Ly,-]$. It preserves the divergence condition since $Ly$ has constant divergence. It acts by the quotient rule on localizations. It changes $r=1$ to zero at unchanged degree and weight. Its value on the specified component is therefore exact by (1).

On the two [exceptional charts](two-cycles.md) use the fixed substitution $X=\tau+U(y+s)$, $Y=M(y+s)+\Xi(y+s)$, with $Ds=-\tau$, $D\tau=0$. The notation $M(y+s)$ means matrix multiplication. Take $U,\Xi$ in the lifted modes (1) of [the resonant calculation](resonances.md#a-normal-lie-algebra-on-a-spectral-chart). The matrix $M$ commutes with $L$, also in the chart with the full two-by-two block. The weighted contraction $H$ there replaces the coefficient of $\Xi$ by $(i+j-2)$ times the corresponding coefficient of $U$. On the substituted normal variables the difference between $H_0$ and $H$ is zero on $X$ and on $Y$ is
$$
                    -L\tau-(Ls)\cdot\partial U(y+s).
$$
This is $DI-IQ$ for the even insertion $IY=Ls$, $IX=0$. The identity includes the support equations by differentiation before taking the residue. Thus **the $H$-image of the degree-seven weight-eight planar component is zero on both charts**. This uses only the fixed normal frame, with all the spectral deformations in either chart retained.

Run `python3 -IB scalar-normal.py | cmp - scalar-normal.log` in this directory.
