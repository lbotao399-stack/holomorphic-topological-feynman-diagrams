# Seven inputs and uniqueness of the second-order primitive

For every integer $D\ge3$, at fixed nonzero cubic coupling, inclusion of the constant two-form equations induces an isomorphism
$$
 H^7(B)_{5D}\ \xrightarrow{\ \simeq\ }\ H^7(A)_{5D}
 \ \simeq\ H^{12}(E)_{5D-10}.                               \tag{1}
$$
The definitions are those of the [tower comparison](README.md). For $D=3,4,5$ all three groups vanish, by [weight five](../../../second-order/README.md), [weight ten](../../../weight-ten/README.md), and [degree twelve at weight fifteen](../../uniqueness/README.md), respectively.

In particular any two invariant strict field-strength primitives of the same specified second-order source in arity seven and weight fifteen which obey the ten constant two-form equations differ by $Q_g$ of a six-input symbol obeying those equations. This permits arbitrary vector and form jets at that weight. The [earlier uniqueness](../ward.md) in its more restrictive jet space fixes an actual symbol there. Here the conclusion is uniqueness up to such a boundary. No additional vanishing on constant fields is imposed on the six-input symbol.

## Puncture in degree seven

Use [the local computation](README.md#3-the-punctured-auxiliary-space) of the total chain complex. With $d=7$, inequality (5) and the arity bound require $j=0$. Base degree $a$ is $0,3,6$ by the integral weights. At $a=3$ the planar weight $r$ is odd. The central element $-1$ in the planar special-linear group then has sign minus on planar chains. It acts trivially on planar homology by the insertion identity for linear fields, excluding this case. At $a=6$ the arity bound is saturated, giving both translations, all the linear and quadratic fields and an exterior power of the cubic fields. The [top bracket argument](eight.md#1-the-puncture-still-vanishes-in-degree-eight) rules out an invariant homology class.

For $a=0$ the planar length is $D+5$ and the weight $r=2D-4$. For $D\ge12$ this is too long. Indeed the cheapest fourteen distinct Hamiltonians modulo constants are precisely those of degrees one through four. Their total weight is $-2+4+10=12$. Every further one costs at least three, giving the lower bound $12+3(D-9)=3D-15>2D-4$.

For $3\le D\le11$ it suffices to compute the diagonal weight zero subcomplex, since the linear-field action on the full homology is trivial. At length $l$ and weight $r$ use exterior words in distinct monomials $p^a q^b$ of positive degree with
$$
 \sum a=\sum b=l+r/2 .
$$
Sort by $(a+b,a)$. For each pair of zero-based positions $i<j$, with exponents $(a,b),(c,d)$, replace them by $(a+c-1,b+d-1)$ at the front with coefficient $(-1)^{i+j}(ad-bc)$, then sort with the exterior sign. Constants and repeated letters give zero. The [integer matrices](seven.py) give the following dimensions and ranks modulo 1009.

| $D$ | Incoming | Dimension | Outgoing |
|---:|---:|---:|---:|
| 3 | 1 | 7 | 6 |
| 4 | 1 | 17 | 16 |
| 5 | 2 | 35 | 33 |
| 6 | 2 | 54 | 52 |
| 7 | 1 | 60 | 59 |
| 8 | 1 | 49 | 48 |
| 9 | 0 | 29 | 29 |
| 10 | 0 | 12 | 12 |
| 11 | 0 | 3 | 3 |

Each pair of lower bounds sums to the dimension. The integer products are zero by the Jacobi identity, checked also in the [receipt calculation](seven.json). This proves vanishing in characteristic zero. Thus the origin comparison and the finite Čech transgression in the tower proof apply to the total homology in degree seven.

## An injection in degree seven

Write $s$ for the auxiliary polynomial degree as in Section 1 of the tower proof. We need the map from the dual Ward homology into the total chain calculation to be injective. For this purpose it suffices to eliminate all positive-$s$ components of a bounding chain on the diagonal of degree **eight**. There is no need to prove exactness throughout the horizontal diagonal of degree seven.

The transpose of the ten-action product takes the dual Ward space into the horizontal kernel at $s=0$. It is injective by the degree-zero [polynomial lifting result](../../../../../../notes/reviews/2026-12-13-constant-tate.md) in lengths six through eight. It is an isomorphism onto that kernel in lengths seven and eight, by vanishing also at position $-1$. In length eight use [uniform descent](../uniform.md). In length seven the same estimates apply at index one with starting arity six. On rank two the positive fiber degree bound is strictly positive after twisting, and fiber degree zero requires $1=D+1-j$ with $0\le j\le2$, impossible. At rank one the top fiber degree gives the lower bound $6+1/2-19/2=-3>-5D/2$. In fiber degree zero a positive operator index would require $1\ge2D-3$, and a nonpositive index would require $7-8\le-2D$. Both are impossible. At the origin the central bound is $3$.

Consider a bounding chain with prescribed boundary at $s=0$. For largest positive $s$ the horizontal reduction of [Section 1](README.md#1-the-finite-chain-replacement) works unless $D=3,s=1$ or $D=8,s=6$. This time both exceptions must be treated. In either case the leading term $\lambda$ has length $\ell=8+s$ and is killed by $L_x$. Its bracket differential $\partial\lambda$ is $L_x$-exact by the next component equation.

To detect this fixed-length horizontal class on the puncture, take origin supports **before** restoring translations. The coefficient module consists of the translation kernel of length $\ell$ tensored with polynomials in $x$, so the supported Čech row again has exponent $-10-c$. Its degree $d=\ell+c$ is strictly greater than eight. Hence restriction to the puncture is injective at degree eight. There one may restore the five translation variables exactly as in [the fixed-length argument](eight.md#3-the-second-exception-cannot-lead-a-cycle). Indeed that Koszul comparison uses a bounded exterior filtration and remains valid after localization in $x$.

The resulting punctured class would be detected on the rank-two orbit by its $L_x$-homology value at a fixed decomposable form. That value is a multiple of the top planar wedge. Its bracket differential is nonzero for either exceptional weight, contradicting the equation for $\partial\lambda$. The class therefore vanishes, so the elimination succeeds and the asserted injection follows.

## Surjectivity and the small absolute groups

For principal weight $5r$ with $r\ge3$ one has
$$
 H^k(E)_{5r}=0\qquad (k\le9).
$$
For $r=3$ use the [stronger low-degree bound](../../uniqueness/README.md). For $r\ge4$ repeat the [translation filtration](../../uniqueness/README.md#relative-classes-as-integrated-symbols) relative to the trace-zero linear fields. With $m$ nontranslation inputs of which $b$ are two-forms, the required pole exponent in the full evaluation including translations is $(r+b)/2$. A subspace of dimension $5-m$ annihilated by all the momenta gives at most $b$ powers of a pole on scaling it, since the vector polarizations have no poles. For $m\le4$ the required $(5-m)(r+b)/2$ exceeds $b$ except at $r=m=b=4$. There the momentum lemma leaves only five translations, so taking out their determinant increases the required exponent to five and excludes that case too. For $m\ge5$ only the five-translation row survives, in ordinary degree at least ten. The filtration by linear fields now gives the absolute vanishing because the relative groups through degree nine vanish. The same conclusion at $r=2$ follows from the weight-ten calculation.

At $d=7$ the auxiliary total homology from the origin is therefore dual to $H^{12}(E)_{5D-10}$ alone. The other term would use $H^9(E)_{5D-5}=0$. Similarly $H^7(A)_{5D}$ has just the common term, since $H^7(E)_{5D}=0$. By [the finite transgression](README.md#5-the-map-that-forgets-the-linear-equations) the composite from the dual integrated homology through the dual Ward homology to the total homology is an isomorphism on that term. Together with the injection just proved this gives (1).

~~~sh
python3 -B seven.py | cmp - seven.json
~~~
