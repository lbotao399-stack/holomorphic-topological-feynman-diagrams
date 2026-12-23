# Commuting nonlinear normal vectors with all five frame directions

At order seven, $T=11$, consider the **global** group $H^{23}_{f=0}(E(5|10))_{55}$. We prove that its restriction is zero on the following moving family. In addition to arbitrary planar Hamiltonians, allow a full $SL_5$ frame, all normal translations and every nonlinear normal vector and two-form commuting with a generic diagonal linear pencil. We also prove $H^{11}(E(5|10))_{55}=0$. The restriction theorem concerns the global image. It does not establish a comparison on the whole invertible stratum.

Write $y$ for the three normal coordinates, $z=(p,q)$ for the plane, $t=y^1y^2y^3$ and $\nu_3$ for normal volume. Choose a traceless invertible diagonal matrix $M$. Use the fields
$$
 U(y)=\sum_{r\ge1} t^r C_r y,\qquad
 Y(y)=My+\sum_{r\ge1} t^r B_r y,
$$
where $C_r$ and $B_r$ are independent traceless diagonal matrices, odd and even respectively. Their coefficients have zero differential. The fields are divergence-free and commute since every trace-zero diagonal field kills $t$. With $s,\tau,x$ and their differentials as in [the normal form restriction](companion.md#restriction-and-residue), substitute
$$
 \begin{aligned}
 X&=(\tau+U(y+s),x(z)),\\
 F&=\iota_{Y(y+s)}\nu_3 .
 \end{aligned}                                                   \tag{1}
$$
Then transport by $g\in SL_5$ with $dg\,g^{-1}$ added to the ambient linear vector. This is a chain map by commutativity, with the same supported residue at $s=0$. Allowing all traceless $C_r,B_r$ accounts for the nonlinear resonant directions at a generic diagonal matrix, including the multiples of $M$.

## Two consequences of the moving frame

Write $P$ for the cohomology-valued residue in (1), now in $H^\bullet_{\rm dR}(SL_5)\otimes H^\bullet(\mathfrak{ham}_2)$ with polynomial coefficients in $C_r,B_r$ at each order. Count the frame degree by $a$, the planar degree by $n$, the number of odd $C$ letters by $h$ and the sum of the indices $r$ on all $C,B$ letters by $R$. As in [the degree calculation](companion.md#restriction-and-residue), each vector at index $r$ has normal weight $6r$ and excess $6r-1$. Thus the planar weight and degree are
$$
                    2(11-R),\qquad n=6+2R-a-h .                    \tag{2}
$$

First apply the frame change on the **ambient** complex, before restricting the jets. This gives the map
$$
 H^{23}_{f=0}(E)_{55}\longrightarrow
 \bigoplus_a H^a_{\rm dR}(SL_5)\otimes H^{23-a}_{f=0}(E)_{55}.
 \tag{3}
$$
The linear change of the ten $f$ coordinates preserves the support ideal and induces the usual invertible change on all-negative Laurent classes. The chain identity follows from the [moving-frame rule](puncture.md#a-global-moving-frame-calculation), including differentiation of the Laurent coefficients. Equivalently, use the augmented localization complex and the pullback of the ten equations of support. On the second factor alone one can now forget support except in the three normal constants, use (1) and take the residue. Therefore **every degree $a$ component of $P$ comes from the indicated lower global group**. The scalar frame classes have degrees given by subset sums of $3,5,7,9$.

In particular $P$ has no term at $h=0$. Indeed on each summand of (3) the [nonlinear selection rule](companion.md#resonant-spectra) applies unchanged with ordinary degree $23-a$ and the frame fixed. The argument before the rule, including (3) there, uses neither a varying frame nor any particular ordinary degree. Here $n=6+2R-a$, so the total degree in $Y$ remains $11-2R$. At $R=0$ the planar degree is at most six. At positive $R$ the rule leaves only $R=1,2$, with zero relative planar groups at weights twenty and eighteen.

Second, change the planar frame by $\ell\in SL_2$. Transforming $x$ by its moving frame gives the same substitution as replacing $g$ by $g\,\operatorname{diag}(1_3,\ell)$. The equality is compatible with the support maps since the planar frame fixes the three normal equations. On comparing the degree-three component in $\ell$, one obtains the following implication:
$$
 P_{a+3}=0\quad\Longrightarrow\quad
  \text{the planar degree-three frame component of }P_a\text{ is zero}.
 \tag{4}
$$
Here $P_a$ denotes the full component of frame degree $a$. Indeed the coproduct on $SL_5$ with the second factor restricted to $SL_2$ can contribute bidegree $(a,3)$ only from degree $a+3$.

We use (4) when the relative planar group in degree $n$ is zero and a possible absolute class comes from degree $n-3$. To make the detection precise, adjoining a scalar exterior $u_3$ to relative planar cochains with $D u_3=p_2$, the second Chern polynomial of the planar linear curvature, computes absolute planar cohomology. The transgression from the flat connection to the negative linear slot gives this comparison by the scalar linear-field filtration, as in [the block calculation](planar-low.md#a-supported-test-with-the-full-planar-algebra). Under the planar moving frame $u_3$ changes by a nonzero multiple of the group primitive modulo exact forms, by the triangle formula for transgressions. Relative cochains stay fixed. Equivalently the component on $SL_2$ is obtained by restricting the pure gauge transgression to its Maurer–Cartan form. Thus for a representative $A+u_3 B$ the degree-three frame component is the absolute image of the relative class $[B]$, up to a nonzero constant. When the relative groups in degrees $n,n-7$ vanish, this detects the absolute class injectively. Indeed the relative image of $[B]$ in absolute cohomology can have kernel only from multiplication by $p_2$ on degree $n-7$. If $[B]=0$, subtract a boundary to leave a relative class in degree $n$.

## Two insertions on the normal vectors

The following argument works also at larger $T$, with $2(T-R)$ in (2). The notation $\partial_{U;V}$ means replacing one copy of the odd normal field by $V$ using the graded derivation. We apply it to the entire substitution, before residue.

Let $I$ be an **even** derivation along (1), with $IX=0$ and $IF=dp\wedge dq$, transported by $g$. Then $DI-IQ$ replaces $X$ by $-Y$ and leaves $F$ fixed. Indeed $F\wedge dp\wedge dq$ gives precisely $Y$ and the two summands of $X$ preserve the plane area. The linear direction $M(y+s)$ contributes zero in cohomology. More generally, inserting a constant traceless diagonal $L$ through $L(y+s)$ inserts a right normal infinitesimal frame change through $Ly$ and replaces $\tau$ by $Ls$. The latter term lowers the number of $\tau$ factors and has zero residue.

For the frame assertion the residue is right invariant under the diagonal normal torus: a right change of frame in this torus is absorbed by the opposite change on $s,\tau$, which leaves the residue unchanged. Hence insertion by $L$ descends to cohomology of the torus-invariant frame forms by Cartan's identity. These compute ordinary frame cohomology by reductivity and connectedness. Represent classes by right $SL_5$ invariant forms, possible by the same argument. On each such closed representative the class of insertion depends equivariantly and linearly on a traceless matrix, with trivial action on the target. It is therefore zero, since the adjoint representation has no invariant functional. This proves
$$
             \delta P=0,\qquad \delta C_r=B_r,\quad\delta B_r=0 .
 \tag{5}
$$

For the second insertion fix $r\ge1$ and set $f_r=t^r$. Use a traceless diagonal field $Z$ with
$$
                 \iota_Z\iota_Y\nu_3=d_{\rm sp}f_r .
$$
Indeed write $Y^i=y^i\lambda_i(t)$, $Z^i=y^i z_i(t)$. The required equation is $\lambda(t)\times z(t)=r t^{r-1}(1,1,1)$, in the three eigenaxes. Both coefficient triples lie in the zero-sum plane. Choose a constant vector in this plane independent of $\lambda(0)$ and divide by the common component of its cross product with $\lambda(t)$, with the order chosen as in the equation. This constructs $Z$ formally. A coefficient using additional indices of sum $L$ has index $r-1+L$. The field commutes with $U$.

Put $\eta=(p\,dq-q\,dp)/2$ and use $K,\omega$ as in [the mixed insertion](companion.md#the-normal-euler-variation-and-the-translation-area). Thus $\mathcal L_x\eta=d_{\rm sp}K$ and $DK+xK=\omega$. In the shifted normal coordinates take the even insertion
$$
                  IX=K Z,\qquad IF=d_{\rm sp}(f_r\eta).
$$
In the vector component of $DI-IQ$, the mixed product of the two forms gives $f_rY$, since $Y(f_r)=0$. The terms involving $U$ cancel by commutativity, and $D$ together with $x$ gives $(DK+xK) Z$. In the form component the two terms are
$$
        d_{\rm sp}K\wedge d_{\rm sp}f_r+
        d_{\rm sp}f_r\wedge d_{\rm sp}K=0 .
$$
The frame and translation terms again cancel by transport. This proves in cohomology
$$
                     \partial_{U;f_rY}P
                          =\omega\,\partial_{U;Z}P .               \tag{6}
$$
The index-zero term of $Z$, possible for $r=1$, is the linear insertion already treated. Both insertions act on the localized coefficients by the quotient rule, so they also give the asserted homotopies with support.

Suppose now there is a term with $h>0$. Take the least $R$ among all such terms, then the least total length in $B,C$ at this $R$. In (6) the right side before multiplication by $\omega$ uses total index $R-1$, hence is zero. The nonlinear part of $f_rY$ differentiates a term of smaller length at the same index, also zero. Thus the leading tensor vanishes whenever a $C_r$ slot is $M$. Only one odd direction per index remains.

On this leading term (5) is the Koszul differential replacing the sole odd letter of index $r$ by the corresponding component of $B_r$ modulo $M$. The other components of $B_r$ are spectators. At $h>0$ every cycle is a boundary: replacing that even component back by the odd letter has anticommutator equal to the total count in the paired letters. The inverse of this count gives a contracting homotopy preserving length and $R$. A preimage must have $h+1$ distinct positive indices on the odd letters. In particular
$$
                         R\ge (h+1)(h+2)/2 .                      \tag{7}
$$

## Lower global groups at weight fifty-five

We need the vanishing
$$
               H^{2}_{f=0}(E)_{55}
            = H^{4}_{f=0}(E)_{55}
            = H^{11}_{f=0}(E)_{55}=0 .
 \tag{8}
$$
For the ordinary groups, follow the [translation row](../../curvature-coupling/third-order/uniqueness/#relative-classes-as-integrated-symbols) in relative cochains. With $w$ forms the determinant exponent is $(11+w)/2$ and $w$ is odd. With at most four nontranslation inputs the common annihilator scaling requires a pole greater than $w$, impossible. At five or more inputs the cited momentum lemma leaves only the five translations. At five inputs the conserving-wave injection holds because there is a form. The required exponent after removing the translation volume is $(13+w)/2>w$, and the five balanced momenta span at most four directions. This proves vanishing through relative degree ten.

At six inputs use the [upper tensor spaces and seven-wave differential](../../curvature-coupling/third-order/uniqueness/six.md). The determinant exponent after removing the translations changes from $(5+w)/2$ to $(13+w)/2$. Its parity stays fixed, so the same signed orbits span the upper spaces. For each fused test multiply its old coefficient by the fourth power of its **own** fused determinant. This gives the following [modular lower bounds](toric.log) at $1009$.

| Forms | Exponent | Upper dimension | Seven-wave tests | Rank |
|---:|---:|---:|---:|---:|
| 1 | 7 | 39 | 47 | 39 |
| 3 | 8 | 116 | 124 | 116 |
| 5 | 9 | 29 | 37 | 29 |

Every determinant is a unit on these tests and the same rational lifting argument applies. The part of the differential preserving $w$ is injective in all three cases, hence relative degree eleven also vanishes. Taking the linear-field cohomology first gives ordinary absolute vanishing through degree eleven. On the [puncture](frame.md), the [weight twenty-two calculation](../../further-twist/coherence/translations/area.md) gives degrees $-2,5,7,14$. None is one, three or ten. The support sequence proves (8).

## Exhaustion at order seven

There are at most two planar translations, so the planar weight is at least $-2$ and $R\le12$. From (7) one needs $R\ge3$. At positive planar weights up to sixteen the only relative degrees that survive are degree seven at weight eight and degree nine at weight fourteen, by [the planar ranks](toric.log). These use the [existing relative chain evaluator](../../further-twist/coherence/translations/ranks.cpp) and the same rational rank bounds as in [the area calculation](../../further-twist/coherence/translations/area.md#relative-chains). At weight zero the only possible invariant relative words are the empty word and the pair of translations with two cubics. Indeed one translation with one cubic has no singlet and two translations with one quartic have none either. At weight $-2$ only the two translations can occur.

Allowing also the planar linear scalar degree three, (2) and (7) leave just the following cases. The last column gives the reason for exclusion.

| $R$ | $h$ | $a$ | $n$ | Exclusion |
|---:|---:|---:|---:|---|
| 7 | 1 | 12 | 7 | (3), (8) in degree eleven |
| 7 | 1 | 9 | 10 | (4) from the preceding exclusion |
| 7 | 2 | 8 | 10 | (4), since $H^{11}(SL_5)=0$ |
| 11 | 2 | 19 | 7 | (3), (8) in degree four |
| 11 | 3 | 21 | 4 | (3), (8) in degree two |
| 11 | 1 | 24 | 3 | (4), since $H^{27}(SL_5)=0$ |
| 12 | 1 | 24 | 5 | (4), since $H^{27}(SL_5)=0$ |

In each application of (4) the relative groups in degrees $n,n-7$ vanish at the stated weight. This proves zero restriction in (1) with the full frame. All identities persist at any invertible diagonal $M$ on the displayed family by regularity. At exceptional spectra there can be additional resonant fields, and the supported comparison in their neighborhoods is a separate question.

Run `python3 -IB toric.py | cmp - toric.log` with a C++20 compiler. It builds both existing evaluators in a temporary directory, replays the determinant adjustment and checks the list above.
