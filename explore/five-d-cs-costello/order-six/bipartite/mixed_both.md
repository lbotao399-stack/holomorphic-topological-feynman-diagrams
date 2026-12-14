# Mixed rings with both parities repeated

Use the [odd-dimensional cycle and power conventions](mixed_rings.md).
Keep all hypotheses except the parity condition on repeated poles.
In particular the two lists have integer entries of multiplicity
at most two, the final edge has positive integral power, and the
other powers are nonintegral half-integers, possibly negative.
The cycle has $m+1$ vertices and $m$ integrations.

**Theorem.** The original convergent integrals belong to
$$
 \pi^{-m/2}\operatorname{span}_{\mathbb Q}
 \left\{1,\ \pi^2,\ \zeta(3)-\frac{2}{21}\pi^2\log2,\
 4\beta(4)+\frac{\pi^2}{6}\beta(2),\
 \frac{\pi^4}{40}-\frac{\log^4 2}{8}
                 -3\operatorname{Li}_4(1/2)\right\}.
 \tag{1}
$$
Here $\beta(k)=\sum_{j\ge0}(-1)^j/(2j+1)^k$ and
$\operatorname{Li}_4(u)=\sum_{j\ge1}u^j/j^4$.
The indicated span is attained already for five vertices in dimension
five, restricting to lists with double entries of **both** parities.
This is a span equality, with no claim of numerical independence.

## One extra integral

The [angular reduction](mixed_rings.md#angular-integral-and-symmetry)
applies unchanged. Multiplicities two suffice for using its functions
$X=J(x), Y=J(c), U=J(tx), V=J(tc)$. In these words the first letter
acts last, so $dU=tX$ and $dV=tY$. The letters $x,c,s,t,l$ are
$d\theta$ times $1,1/\cos\theta,1/\sin\theta,\tan\theta,\cot\theta$.
Write $S=\sin\theta$, $C=\cos\theta$.
The new weight-four products are $U^2,V^2$. Their coefficient
differentials have odd powers of both $S,C$, as do those of $XU,YV$.
All four coefficients are regular at $C=0$. Indeed if a pair
$r+u\ge f$ can cause a pole there, both indices are simple and
of opposite parity by the radial cuts. Then neither inner function
has a second integral. This argument allows upper power
subtractions on signed edges.

A useful observation replaces the lower-index test for $XU$,
which could now involve **two** double entries. Put $z=S^2$.
Every coefficient differential with odd powers of both $S,C$
is rational in $z$ with possible poles only at $0,1,\infty$.
Regularity in $C$ at zero means regularity at $z=1$, since a pole
there would pull back to at least a simple pole in $C$. The germ
substitution $\mathcal R$ of the original proof acts on $z$ by the
involution
$$
                    z\longmapsto -z/(1-z).
$$
Thus if two such differentials are exchanged up to sign and regular
at $1$, both are regular at infinity too. Each is then the derivative
of a polynomial in $1/z$ with zero constant term. Indeed the only
possible Laurent terms of the differential are $z^{-j}\,dz$ for
$j\ge2$.

Let $dD$ be the coefficient of $U^2$, with $D$ the above primitive,
and put $B=D(1)$. Since $\mathcal R(U)=-\mathrm iV$, the coefficient
of $V^2$ has primitive
$$
             D_*=-\mathcal R D,\qquad D_*=O(C^2)\quad(C\to0).
$$
Integrate both by parts with common cutoffs. Their boundary terms
are $D U^2+D_* V^2$. The new coefficients of $XU,YV$ are respectively
$-2Dt,-2D_*t$. Split
$$
 Dt=B(l+t)+[Dt-B(l+t)],\qquad
 D_*t=Bl+[D_*t-Bl].
$$
Indeed $t=dz/(2(1-z))$, $l=dz/(2z)$, so the bracketed terms are
regular at $1$. The two are exchanged by $\mathcal R$, since
$\mathcal R(t)=-t$ and $\mathcal R(l)=l+t$.
Consequently the combined $XU,YV$ coefficients, retaining just
the bracketed terms from this step, obey the rational observation.
Choose the primitive of $XU$ zero at infinity and its transform
for $YV$. That transform vanishes at least quadratically in $C$.
These are exactly the properties used thereafter in the
[weight-two reduction](mixed_rings.md#weight-two). The $UV$ term
and the pair $XV,YU$ keep their original parities and calculation.

At the upper endpoint the only new boundary contribution is $B U^2$
up to an error vanishing against powers of logarithms. The lower
Laurent constants are rational since all four functions have rational
Taylor series in $S$. Use $d(U^2)=2tXU$ before taking any finite
part. The $t$ term cancels and the sole additional period is
$$
 \begin{aligned}
 -2B L,\qquad L&=\int_0^{\pi/2} l(XU+YV)\\
               &=J(lxtx)+J(lctc)+2J(ltxx)+2J(ltcc).
 \end{aligned}                                                   \tag{2}
$$
It converges at both ends. The gamma prefactor in (1) of the
original angular reduction is unchanged. All subsequent residues
and endpoints therefore use the original four constants and $L$.

## Exact evaluation of the extra period

The [verifier](mixed_both.py) uses the convergent words and
regularized product identities proved in
[the four-edge calculation](../unaligned/one.md#exact-evaluation-of-the-last-angular-constant).
Here are the alphabet, extra relations and target explicitly.
Set $y=\tan(\theta/2)$ and on $[0,1]$ use letters
$$
 Z=dy/y,\qquad B_j=\frac{\mathrm i^j\,dy}{1-\mathrm i^j y}
                  \quad (j=0,1,2,3).
$$
Writing $J$ also for the same ordered integration on this interval gives
$$
 x=-\mathrm i(B_1-B_3),\quad c=B_0-B_2,\quad
 t=B_0+B_2-B_1-B_3,\quad l=Z+B_1+B_3 .
$$
Words may not begin with $B_0$ or end with $Z$. Take real parts,
so words exchanged by $B_1\leftrightarrow B_3$ have the same value.
There are 218 conjugacy classes at weight four.

For each product of two admissible words of total weight four,
subtract its strict-index product expansion from its shuffle
expansion. In the strict-index series the word
$Z^{k_1-1}B_{a_1}\cdots Z^{k_d-1}B_{a_d}$ uses indices
$n_1>\cdots>n_d>0$ and factors
$\mathrm i^{(a_j-a_{j-1})n_j}/n_j^{k_j}$ with $a_0=0$.
Ties add exponents and phase differences. This gives 376 relations.
For the 80 products of $B_0$ with an admissible weight-three word
the leading divergent terms agree as well. In both expansions
the sole divergent word is the prepended one. After subtracting
the leading harmonic sum or cutoff logarithm times the finite
value, its remaining series is the same absolutely convergent
sum of the inner truncation error divided by the outer index.
This is the regularization proved at the cited link, implemented
by [rows](../unaligned/one_beta.py).

For each of the 218 classes also use $y\mapsto(1-y)/(1+y)$.
Reversing the word and including the sign from reversing each
oriented differential replaces
$$
 \begin{array}{c|ccccc}
 & Z & B_0 & B_1 & B_2 & B_3\\ \hline
 & B_0-B_2 & Z+B_2 & B_2-B_3 & B_2 & B_2-B_1 .
 \end{array}
$$
The reflected words remain admissible. The target row is
$$
 4L-9J(ZZZB_0)+12J(B_2 B_2 B_2 B_2)
                 -12J((Z+B_2)^3 B_2).
$$
Powers inside words mean concatenation. The exact integer matrix
of these 674 rows has rational rank 208 both before and after
adjoining the target row. Thus the target vanishes.
The three word values here are $\pi^4/90$, $\log^4(2)/24$ and
$-\operatorname{Li}_4(1/2)$, the last by $u=y/(1+y)$.
This gives $L$ as the last entry of (1).

## Witnesses and checks

Use doubled powers $b_i=2\beta_i$ and doubled tilts $c_i$
in the [receipt](mixed_both.json). To recover the ordinary powers
to the origin use
$2\gamma_i=d-(b_{i-1}+b_i+c_i-c_{i-1})/2$, cyclically.
The script returns coefficients in (1) in that order, including
the rational part of the gamma prefactor. The five witness rows
have determinant $-7696581394432$.
They come from all 26 multisets of the four odd edge and tilt pairs
in dimension five with both parities repeated. Indeed the strict cut
against the integral edge gives $-f<b_i<5$ and $|c_i|<b_i+f$.
Test the other cuts, integrality and the multiplicities. The grouped
endpoint condition is automatic here, since $2|P_+|\ge8>f$.
Only these unordered data are counted, since permuting the pairs
does not affect the two lists or the integral. The two lists
are interchanged by negating all tilts, checked on each row.

The extra coefficient in (2) is also computed directly, independently
of the word shuffle. For odd $r$ the coefficient of $U$ in $H_{r,2}$
is $4\mathrm B(h/2,r/2)/\pi$ when $h+r>0$, and zero otherwise.
Indeed the coefficient of $X$ in $H_{r,1}$ is its upper constant
divided by $\pi/2$, since its Laurent part is odd in $C$. This
constant is the beta integral continued by subtracting its upper
powers. For negative odd $r$ no subtraction involves a logarithm,
so continuation gives that same finite part. A reciprocal gamma
zero accounts for the case $h+r\le0$. The additional factor two
comes from $dH_{r,2}=2tH_{r,1}$.

For a contributing pair of $U$ coefficients one has $r,u\ge2-h$.
The two monomials $S^a C^b\,d\theta$ have $a=3-2d$ and
$b=f-1-r-u,f+1-r-u$ positive odd, with $a+b\le-f$.
Expanding $(1-S^2)^{(b-1)/2}$ and integrating each power of $S$
therefore gives a primitive vanishing at infinity. Its value at
$z=1$ is
$$
 \sum_{j=0}^{(b-1)/2}
 \frac{(-1)^j\binom{(b-1)/2}j}{a+1+2j}.
$$
This procedure checks $-2B$ on every example. Three additional
signed rows in dimensions seven, nine and thirteen require upper
power subtractions, have both parities repeated and have nonzero
extra coefficient.

~~~sh
python3 -B mixed_both.py | cmp - mixed_both.json
~~~
