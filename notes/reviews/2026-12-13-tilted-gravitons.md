# The rooted secondary bracket on all single-graviton jets

Use the absolute $U(N)$ convention, $\tau=1/2$, of the [normal bracket](../../explore/twisted-holography-N4/annular-handle/unmarked/translations.md), with the second input fixed. Allow both tangent differentials and arbitrary independent tangent Taylor jets at the two inputs. We prove closure on the **single** gravitons at every $N\ge1$, with an explicit ordered formula on cochains. The output retains the root convention. This statement does not require antisymmetry of a bracket on representatives with arbitrary total tangent derivatives.

## Inputs and answer

Take two commuting triples $a,b$, two independent anticommuting pairs $h,k$ and two anticommuting triples $\rho,\sigma$. All odd parameters anticommute also with odd fields and are placed on the left. On the odd matrix superfield $C(x,\theta)$ use the odd derivatives
$$
 U=a\cdot\partial_\theta+h\cdot\partial_x,\qquad
 V=b\cdot\partial_\theta+k\cdot\partial_x
$$
with left odd derivatives. Write $A=UC,B=VC$. These even matrices have $UA=VB=0$. For lengths $p,q\ge2$ take the generating traces $\operatorname{Tr}(A(x,\rho)^p)$ and $\operatorname{Tr}(B(y,\sigma)^q)$. The points $x,y$ are formal tangent displacements. With $d=\rho-\sigma$ put
$$
 \omega=\det(d,a,b),\qquad H=\tfrac12\det(a,d,d)
               =a_1d_2d_3-a_2d_1d_3+a_3d_1d_2 .
$$
The determinants expand in the indicated column order. In particular the two odd columns in the last expression give twice the indicated polynomial before division by two.

The exact interaction-dressed bracket on these generating expressions is
$$
 \boxed{\displaystyle
      \tau p q\left[(\omega-HV)
          \operatorname{Tr}(A^{p-1}B^{q-1})\right]_{(y,\sigma)} .}   \tag{1}
$$
Here $V$ acts before substituting the common point. In cohomology replace the ordered trace by the average over all shuffles of the two powers. That average is the coefficient of $t^{q-1}$ in $\operatorname{Tr}((A+tB)^{p+q-2})$ divided by $\binom{p+q-2}{q-1}$. Its $V$ derivative is also a linear combination of tangent and odd Taylor coefficients of that same single graviton. This proves the stated closure, including dependent $a,b$ and zero normal labels. All equalities use supernumber extension of the operations, so any component can be read by the ordinary graded coefficient rule.

## Root displacement and contact signs

The [two-graviton vanishing](../../explore/twisted-holography-N4/annular-handle/unmarked/protected.md#absolute-secondary-bracket) removes every positive loop contribution. In particular an even tangent derivative does not change any divisibility by an odd difference. The remaining physical edge joins the two inputs. Its kernel in the [current convention](../../sources/LLC_main.tex#L1868) is $\exp(-(x-y)\cdot L)$, where $L$ differentiates the surviving letters at the first vertex. This follows at once from Kirchhoff current balance on that single edge. The surviving first letters are translated by $x$ and the second by $y$, so all remaining letters are evaluated at $y$. The contracted tangent derivatives at the two ends insert $-L,+L$, respectively. This proves the independence of the first common tangent displacement directly.

The odd delta is $D=d_1d_2d_3$. With the $p q$ choices of cyclic labels and the color completeness factor $\tau$ removed, the ordered differentiated edge is
$$
               (a\cdot\partial_d-h\cdot L)
               (-b\cdot\partial_d+k\cdot L)D.                  \tag{2}
$$
Indeed one differentiates the common superfield pairing with its two odd derivatives in input order. The sign convention is fixed by $a=(1,0,0),b=(0,1,0)$, for which $-\partial_{d_1}\partial_{d_2}D=d_3$, as in the normal matter pairing. Inserting derivatives with odd coefficients uses the same edge, with the coefficient of the second derivative moved past the first odd derivative when expanding. Formula (2) is therefore the polynomial
$$
   \omega-H(k\cdot L)+(b\cdot\partial_d D)(h\cdot L)
                     +D(k\cdot L)(h\cdot L)
$$
acting on the surviving first block $R(d)=A(y,\sigma+d)^{p-1}$ before joining the second. This block obeys
$(a\cdot\partial_d+h\cdot L)R=0$ by $UA=0$.

To simplify (2) we may first take $a,b$ the first two coordinate vectors, completing any independent pair to a determinant-one frame. Then $\omega=d_3$, $H=d_2d_3$, and
$$
  (d_3-d_1d_3\,h\cdot L)R
       =d_3 R(0)-d_2d_3\partial_{d_2}R(0).
$$
The $d_1$ terms cancel because $h\cdot L$ acts as $-\partial_{d_1}$ on $R$. Similarly
$$
   (-d_2d_3\,k\cdot L+D(k\cdot L)(h\cdot L))R
             =-d_2d_3(k\cdot L)R(0).
$$
The signs use the anticommutation of $k$ with $d_1$. Thus (2) on $R$ gives exactly $(\omega-HV)R$ at the common point. Since $VB=0$ the $V$ may act on the entire trace there. Polynomiality extends the calculation from independent pairs to all parameters.

## Exchange primitive at tangent jets

With $Q_0 C=C^2$, the variation of $VU C$ is
$$
               Q_0(VU C)=C(VU C)+(VU C)C+AB-BA .
$$
The variations of $A,B$ are their ordinary gauge commutators with $C$. In a traced word, replacing an adjacent difference $AB-BA$ by $VU C$ is thus a primitive after the gauge terms cancel. Its higher variations vanish on the nose. In a term of $Q_n$, $n>0$, the $n+1$ ordinary vertices remaining after removing the insertion form a forest, since an ordinary cycle repeats an odd difference delta. With $s$ components this leaves $2n+1-(n+1-s)=n+s$ spokes. After collapsing the ordinary deltas, every spoke to a fixed component is divisible by the same odd linear form in the difference between the insertion and that component. Take any nonzero covector annihilating both $a$ and $b$. Even the two derivatives on the exceptional letter $VU C$ preserve that factor because both odd directions annihilate it. Thus at most $s$ spokes survive. Self-contractions at the insertion also vanish by the same factor at zero difference. This proves the variation claim for every adjacent exchange, including words with tangent derivatives.

Summing exchanges and averaging gives a primitive $Z$ of the ordered trace minus the symmetrized trace. The odd derivative $V$ anticommutes with the full differential on the translated family, by the odd and tangent translation identities or by coefficientwise differentiation. Therefore the required primitive for the difference of the two bracket expressions is $\tau p q(-\omega+HV)Z$ at the common point. This proves the cohomological assertion without any assumption about a homotopy preserving the tilt of a propagator.

## Independent checks

In the [closed three-slot calculation](../../explore/twisted-holography-N4/annular-handle/unmarked/bulk-gravitons.md), multiplication by $\exp(h_1v_1+h_2v_2)$ sends $v_1v_2,v_2,v_1,1$ to top coefficients $1,h_1,-h_2,-h_1h_2$. Right multiplication by the ordered odd delta reads the normal argument. The three slots have barred degree five and need rank at least three by insertion of a missing normal generator on the regular slot. This excludes $2g+b\ge2$. One extra flux would give seven barred degrees and a line supplying another four, exceeding the two top fives. The test thus reads the displayed generating functions in the stated sector. On a common parameter plane the tangent term from $\theta_i\kappa_{ia}$ has the plus sign by left differentiation. At the origin the first ghost jets are diagonal in the Wick evaluation and self-covariances of one scalar combination cancel. Common translation then gives the stated products and rank relations. The independent parameters used in (1) concern the secondary bracket, not ordinary multiplication at unequal points.

The [exterior calculation](2026-12-13-tilted-gravitons.py) tests (2) versus (1) with the unexpanded odd delta, all seven odd parameters and every monomial of $d$ as a primitive of $R$. This suffices on the dense chart $a_1\ne0$ since multiplication by $d_1/a_1$ anticommutes with $a\cdot\partial_d+h\cdot L$ to the identity. The polynomial degrees after this substitution of $R$ are at most two in $a$, one in $b$ and three in the two commuting jet momenta. The triangular interpolation grids in the [receipt](2026-12-13-tilted-gravitons.json) therefore suffice coefficientwise.

~~~sh
python3 -B 2026-12-13-tilted-gravitons.py | cmp - 2026-12-13-tilted-gravitons.json
~~~
