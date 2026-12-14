# Independent verification of the aligned prism with insertions

I checked [the arbitrary-word reduction](../../explore/five-d-cs-costello/order-six/aligned-currents/)
on the three original graphs 383–385. A second angular calculation uses
[ordered radial logarithms](2026-12-13-aligned.md). It also supplies
a uniform pole proof by pairing elementary exponentials at each integer.
In addition to the fixed-component minors at the sample frame, the
geometric span at **every rational frame with both terminal brackets
nonzero** is exactly
$$
 \mathbb Q\pi^3+\mathbb Q\pi^5+\mathbb Q\pi^7
$$
at each length at least two if component labels and edge labels may both
vary. All assertions concern geometric integrals before the heat and
colour factors.

## Reduction and the two ends of the length integral

Use the [core chart](../../explore/five-d-cs-costello/order-six/six-core/two.md)
with positive resistances $T$, measure $\prod d\log T_i$ omitting
one fixed slot and scalar weight $T^\alpha/U^q$. Here $U$ is the sum of
the 75 squarefree monomials of spanning-tree complements on the
nine-edge prism. For a nonempty proper set $S$ of edges let $h(S)$
be the number of independent cycles supported there. The
[check](2026-12-13-aligned-currents.py) starts with the **unaveraged**
time polynomial, retaining the offsets of both marked edges.
All 1,499 distinct powers at $q=13/2$ satisfy
$\sum_{i\in S}\alpha_i>q h(S)$ for all 510 subsets. These are
sufficient by sorting lengths and choosing a minimum-weight spanning
tree in each order. Indeed the tree takes the maximum forest in each
initial segment, so its complementary monomial alone gives the
required integrable upper bound on the inverse determinant.
A shift by any complement raises $q$ by one and the sum on $S$ by
at least $h(S)$.

On the cycle $F=\{0,1,3,5\}$ the four vertices support all reduced
sources. When a complement meets $F$ just in edge $i$, the tree contains
the other three edges of $F$. Thus the signed paths between all sources
depend only on $i$. The same holds for the 19 lifted currents because
each is affine in the reduced currents with polynomial coefficients in
the local length fractions. Setting $D_i=T_i\partial_{T_i}$, subtract
from a current numerator the sum of $D_i U$ times those four respective
coefficients. The remainder has only complements meeting $F$ at least
twice. The path check counts 32 complements meeting it once, 32 twice,
ten three times and one four times.

For a product $B$ of $r-1$ other current numerators and the term
$D_iU$ integrated against $T^\alpha/U^{q+r}$, choose a fixed slot
outside $F$. The primitive in $d\log T_i$ has factor
$$
 \frac{T^\alpha B}{U^{q+r-1}} .
$$
With the other variables fixed, $U$ is affine with positive constant
and leading terms. Since $B$ has degree at most $r-1$ in $T_i$, the
primitive tends to zero at the lower end by $\alpha_i>0$, and at the
upper end by $\alpha_i-q<0$. The latter follows by taking $S$ to be
all other edges, of cycle rank three. Thus the replacement is
$(\alpha_i B+D_i B)/(q+r-1)$ against $T^\alpha/U^{q+r-1}$ with
positive sign. Every term is absolutely integrable by the same
complement bound. The arm weights at either share endpoint have
exponents at least $-1/2$, and the additional local polynomial is
bounded. These facts justify iterated integration without an extra
boundary regularization. Differentiation keeps exactly those
complements containing $i$ in the affected factor. Its coefficients
still depend only on the missing edge when one edge of $F$ is missing.
Induction on $r$ follows.

## Arbitrary shifts and the infinite angular sum

In the [radial calculation](2026-12-13-aligned.md) let $N=2q$ be
the current odd dimension, $\nu=q-1$, and use $N,2N$ instead of
$13,26$. For doubled powers $(a,b,c,d,e,f,g,h,i)=2\alpha$ the
doubled rim powers $R$, doubled spokes $S$ and chord exponent $H$ are
$$
 R=(a,2N-a-c-h,2N-b-e-i,b),\quad
 S=(d,c,2N-c-i-d-g,i),\quad H=(a+b+d+f-2N)/2 .
$$
The [replay](2026-12-13-aligned-currents.json) tests every raw power
and all 43 allowable one-step changes. Each change has
$\Delta H\ge0$, $\Delta R_i\le2$, and
$\sum\Delta R_i-2\Delta H-6\le0$. Hence
$d_i=\nu-R_i/2$ remain nonnegative integers and
$\sum R_i-2H-3N\le-3$. The tilt is
$\ell_i=N-S_i-(R_{i-1}+R_i)/2+H\mathbf1_{i\text{ even}}$.
The minimum over the 14 proper radial cuts $A$ of
$$
 \sum_{i\in\partial A}R_i/2-
 \left|\sum_{i\in A}\ell_i\right|-
 H\mathbf1_{A\text{ separates }0,2}
$$
starts positive and cannot decrease. In fact evaluating the same
expression on the increments gives 408 zeros, 188 twos and six fours.
Subadditivity of absolute value then gives the claim for any sequence.
This covers the growing exponential modes at negative rim powers as
well as the ordinary decaying ones.

Write $s=n+\nu$ for harmonic degree $n$. For a rim log-radius difference
$r$, the large-$s$ eigenvalue, up to a constant, is
$$
 e^{-(s-d_i)|r|}
 \int_0^1 t^{s-d_i-1}(1-t)^{d_i}(1-te^{-2|r|})^{d_i}\,dt .
$$
After $t=e^{-v}$ every $s$ derivative inserts $-(v+|r|)$.
Bounding the last two factors by $v^{d_i}(v+2|r|)^{d_i}$ and
scaling $v$ proves the bound
$C_m s^{-2d_i-1-m}e^{-s|r|/4}$ for every fixed derivative order $m$.
On the product $B(s)$ from the two right edges, one chord acts by
$$
 2(\cosh z_0-1)B(s)-B(s+1)+2B(s)-B(s-1)
 -\frac\nu s(B(s+1)-B(s-1)).
$$
Here $z_0$ is the chord log-radius difference. Its modulus is bounded
by the sum of the two right log-radius gaps. The first term gains two
powers of $s$ by $2(\cosh z_0-1)\le z_0^2 e^{|z_0|}$. The others
gain two by integrating the second or first derivative over bounded
shifts, including $s^{-1}$ in the latter. These estimates persist
under every fixed derivative, allowing a smaller positive exponential
constant at each step. For fixed $H$ the total gain is $s^{-2H}$.
Include the degree-$2\nu$ multiplicity and integrate the three free
log radii, costing $s^{-3}$ by dilation. The grouped degree bound is
$$
 C s^{2\nu-7-2\sum d_i-2H}
 = C s^{\sum R_i-2H-3N-1}\le C s^{-4}.
$$
This justifies summation even if individual chord expansions would
fail absolute summability. The constants may depend on the word.

## Pole cancellation using ordered gaps

At fixed log-radius shift $j$ let $C_{\delta,j}(s)$ be the coefficient
of the angular shift $\delta$ after $H$ chord multiplications. As in
the main proof, the operator preserves even polynomials in $s$,
coefficientwise in the radial exponential. Interpolation on
$(s+\delta)^2$ gives only simple poles at integers $s_0$ with opposite
residues for $\delta$ and $\delta'=-2s_0-\delta$. Indeed all shifts
for a fixed $j$ have the same parity, and at most one other node
can coincide with a given node. At the collision the residue
equations on the distinct remaining nodes are invertible.

Without that transfer, each [ordered-gap term](2026-12-13-aligned.md)
has four elementary eigenvalue factors and three radial gaps. Each
eigenvalue term apart from its gamma constant is
$$
 \frac{(-1)^k\binom{d}{k} e^{-(r+2k-d)|v|}}
 {(r-d+k)_{d+1}},\qquad
 r=s\text{ or }s+\delta,\quad 0\le k\le d ,
$$
where $v$ is the corresponding log-radius gap and $(x)_j$ denotes
the rising factorial. Each factor has only simple integer poles.
The gaps have linear denominators. A middle gap with nonadjacent
vertices cancels in the four orders having that first pair, by
additivity of its cut cost. For any remaining cut its coefficient
of $s$ is two and its constant is even, by odd rim powers, even
spokes and $H+j+\delta$ even. Thus every fixed transfer has only
integer poles of order at most seven before multiplication by
$C_{\delta,j}$.

An eighth-order pole after multiplication would require all four
eigenvalue terms and all three gap integrals to have poles. On a
right edge put $r_0=s_0+\delta$. A necessary and sufficient condition
for its elementary factor to have a pole is $k'=k+r_0\in[0,d]$.
Apart from the exponential its residue equals
$$
 \frac{(-1)^{d-r_0}}{d!}\binom dk\binom d{k'} .
$$
Changing to $\delta'$ and $k'$ replaces $r_0$ by $-r_0$, preserving
this residue and the **whole linear rate** $s+\delta+2k-d$.
Apply this on both right edges. Every gap factor therefore agrees,
including its slope, and every order-seven leading term has an
equal partner. Opposite transfer residues cancel the candidate
order eight. This argument works directly on exponentials and
requires no deformation through separating contours.

Finally negate $s,\delta$, complement each $k$ to $d-k$, and reverse
the radial order. Each of the four elementary fractions and each of
the three gap denominators changes sign, as does the odd multiplicity.
The transfer is unchanged. The resulting rational summand is even,
and the multiplicity kills all positive half-integers below $\nu$.
Tangent residues as in the bare calculation give only even powers
$2,4,6$ of $\pi$. The scalar gamma quotient carries $1/\pi$ and the
two share integrals each carry $\pi$.

## Sharp minors at all nonsingular rational frames

Use the source coordinates $p_0=(1,0)$, $p_1=(-1,1)$,
$p_2=(c,d)$, $p_3=(-c,-1-d)$ of the main calculation, with
$c\ne0$. Passing from any rational balanced assignment having both
terminal brackets nonzero to this frame is invertible over the rationals.
It rescales the bare density by a nonzero rational factor and takes
rational combinations of the two current components.

The downstream tail fractions are $m,n$ on the left and $v,w$ on
the right. The entering current $Y$ and first branch current $Z$
obey
$$
 Z=u(Y+mp_0+np_1)-\mathbf1_{\rm split}mp_0.
$$
The share $u$ is integrated against a beta weight of parameters
$(5/2,1/2)$ or $(3/2,3/2)$ on the unsplit or split arm respectively.
Its mean $a$ is $5/6$ or $1/2$. The bare density after removal of
this weight, as well as $Y$, is independent of $u$.
Taking the mean of $Z-aY$ gives $(a-\mathbf1_{\rm split})mp_0+anp_1$.
Since the two sources are independent, this recovers both tail
moments by rational combinations of actual edge moments. The same
holds on the other arm. The two independent shares allow products
of one such difference on each side. Thus the rows represented by
$$
 1,\ m,\ n,\ v,\ w,\ mv,\ mw,\ nv,\ nw
$$
are available using words of length at most two. A unit is the signed
sum of incident currents at a marked vertex divided by a chosen
nonzero source component. All these rows can therefore be taken at
any common length at least two.

For clarity let a row stand for its three rational coefficients of
$\pi^3,\pi^5,\pi^7$ **divided by $c^2$**. In every determinant take
the first row to be $1$. The next two row polynomials and determinant
are as follows.

| Graph | Second | Third | Determinant |
|---|---|---|---|
| 383 | $v+m$ | $5w+m-6mv-6mw$ | $87631253 c^2(1+c^2)/1688818688700604265948774400000000000$ |
| 384 | $5v-6mv$ | $5w-6mw$ | $87631253 c^4/569976307436453939757711360000000000$ |
| 385 | $mv$ | $mw+nv+nw$ | $87631253 c^2(1+c^2)/11542020225588192280093655040000000000$ |

The calculation expands the full offset density in the two lead
simplexes and both pairs of tail fractions. For $m^i n^j$ the
integral on $0<n<m<1$ gives $1/((i+j+2)(j+1))$ and on the full
square gives $1/((i+1)(j+1))$. This avoids a recurrence in signed
powers of $m-n$. The nonzero determinants and transcendence of
$\pi$ prove sharpness. If either terminal bracket vanishes the
pre-integration density vanishes already. The upper bound then
holds trivially. For the stronger prescribed-component claim at
$(c,d)=(2,3)$ I checked the first-row minors and padding argument in
[the fixed-list proof](../../explore/five-d-cs-costello/order-six/aligned-currents/).

## Independent replay

The script reuses the core exterior polynomial and the elementary
functions in [the previous replay](2026-12-13-aligned.py). For all
3,357 scalar orbits after one admissible shift, plus three higher
tests, it computes the angular coefficients on the 24 radial orders
and compares against the contour calculation. These 663,033 finite
terms reach $N=25$, doubled rim power $-5$, chord power 12 and pole
order seven. The subset minima in the receipt are doubled.

For the current comparison, route the three independent charges on
the unique tree paths $1\to2$, $8\to1$, $7\to2$, respectively. Their
coefficients are the total left source and the two arm offsets.
Subtract the single-hit path matrices and use
$\alpha_i/q$ for the four derivative contributions. Undo the offsets
on the two marked edges, combine both branches by the share means,
and add the source jump at each downstream segment. The resulting
114 rows, each of three rational entries, compare directly to
[the original first-current table](../../explore/five-d-cs-costello/order-six/aligned-currents/word.json).
This also tests the sign of each of the physical branch lifts.
The review leaves the exterior polynomial computation to the
[earlier two-arm checks](../../explore/five-d-cs-costello/order-six/six-core/two.md).

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -B 2026-12-13-aligned-currents.py | cmp - 2026-12-13-aligned-currents.json
~~~
