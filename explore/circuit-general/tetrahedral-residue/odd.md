# The cubic power of pi from one square root at infinity

Take the [tetrahedral integral](README.md) with $q=n+3/2$, $n\ge1$
integral, and exactly one half-integral power. Use the same strict
inequalities as there. Relabel so the half-integer power is $f$ on
edge 01. Keep the other powers $a,b,c,h,e$ in that order. In the
[normalization of the half-integer cut](../../five-d-cs-costello/order-six/k4/period.md)
the two rational channels multiply $\pi,\pi^3$. The latter has
the following formula, using the same Gram polynomial as at integer
denominator power.

In $P(1,v,w,r,s,T)=-T^2+A T+B$ take the square root of $-P$ with
leading term $T$ at infinity. Then
$$
\boxed{\displaystyle
 [\pi^3] I_q=
 \frac{\Gamma(f)\Gamma(a)\Gamma(b)\Gamma(c)\Gamma(h)\Gamma(e)}
      {\Gamma(q)(2n)!}
 [v^{a-1} w^{b-1} r^{c-1} s^{h-1} T^{e-1}]
                  \frac{P^n}{\sqrt{-P}} .}                       \tag{1}
$$
The powers on the last variable refer to its Laurent expansion at
infinity. For example $q=5/2$, $f=3/2$, $a=b=c=h=1$, $e=2$ gives
$P=-T^2-T$ at zero in the four other variables. The coefficient of
$T$ is $-1$, so the $\pi^3$ coefficient is $-1/3$.

## Dimension change and the boundary

Use equation (2) of the [integer calculation](README.md#dropping-to-dimension-four)
with $D=3-2\epsilon$. The same common convergence region with
variable dimension justifies expanding $P^n$ before continuation.
The dimension prefactor at zero is
$$
 \frac{\Gamma(1)\Gamma(1/2)}{4^n\Gamma(n+1)\Gamma(n+1/2)}
       =\frac1{(2n)!}.
$$
For the shifted indices consider first a nonpositive middle index,
so that $T=(k-l)^2$ occurs to a nonnegative power $d$. At fixed
$v,w,r,s$ average $T^d$ over the angle of the two loop vectors
transverse to $p$. Their squared lengths transverse to $p$ are
$$
     V=v-(1+v-w)^2/4,\qquad R=r-(1+r-s)^2/4 .
$$
Set $L=v+r-(1+v-w)(1+r-s)/2$. Thus $T=L-2\sqrt{VR}\cos\theta$
and $P=4VR-(T-L)^2$. The average is a polynomial in the four
variables, regular in $D$ at three. Indeed odd cosine moments
vanish and the even moments at degree $2i$ are
$\prod_{j=1}^i(2j-1)/(D+2j-3)$, by the angular beta integral.
After averaging, integrate each monomial by the two separate
scalar bubbles. The finite polynomial calculation is valid
initially for large $D$ and generic powers with convergent
individual terms, and then meromorphically.

The scalar bubble $G(i,j)$ in the
[cut calculation](../../five-d-cs-costello/order-six/k4/period.md)
at dimension three vanishes for every integer pair except
$(1,1)$, where it is $\pi^{3/2}$. Indeed a nonpositive index
gives zero at generic dimension. For positive indices of sum
at least three, $1/\Gamma(D-i-j)$ vanishes and all numerator
gamma factors stay regular. Consequently a polynomial numerator
paired with the four side denominators gives $\pi^3$ times just
the coefficient leaving four powers one.

It remains to check that no other term changes this channel.
For a positive middle index and four positive sides, apply the
[triangle recurrence](../../nonSP/verify/k4_periods/README.md#reduction-to-two-bubble-products).
At each positive node $D-a-b-2e$ is strictly negative at zero.
On reaching a zero middle index at least one of the two upper
powers has increased, so the corresponding bubble gives zero
at dimension three.

For a missing side with the middle index positive, expand the
polynomial on that side as in (3) of the integer calculation.
Integrate the adjacent loop first and reduce scalar products with
$p$ by differences of squared distances. The first tensor bubble
has two integer powers. By gamma recursion it gives rational
functions of $\epsilon$ multiplying
$$
           \Gamma(1/2+\epsilon)\Gamma(1/2-\epsilon)^2
                                      /\Gamma(1-2\epsilon).
$$
In the second loop one power is integral and the other is a
half-integer shifted by $+\epsilon$. Its common factor is
$$
 \frac{\Gamma(1+2\epsilon)\Gamma(1/2-\epsilon)\Gamma(1-2\epsilon)}
      {\Gamma(1/2+\epsilon)\Gamma(1/2-3\epsilon)}.
$$
These formulas also cover zero terms by taking rational multiplier
zero. The product is regular with value $\pi$. All terms of this
type have the very same factor. Their combined rational multiplier
has no pole because the full integral converges and the separate
two-bubble part above is regular. Thus they only give the linear
power of $\pi$.

Finally, at dimension three the generating series for the
transverse averages is
$$
 \sum_{d\ge0}\langle T^d\rangle\,z^{-d-1}
 =\frac1{\sqrt{(z-L)^2-4VR}}
 =\frac1{\sqrt{-P(1,v,w,r,s,z)}} .
$$
This follows immediately by the binomial series using the even
moments just given. Multiplication by a term $z^i$ of $P^n$
selects the moment of degree $i-e$ at $z^{e-1}$, so contributions
start precisely at $i=e$. The two-bubble calculation and the
normalization of the cut prove (1).

## Exact cancellation test

Put $j=2n-e$. The Laurent coefficient uses degree $j$ of
$(1-Az-Bz^2)^{n-1/2}$, where now $z=1/T$. In either pair
$(v,w)$ or $(r,s)$ the degree of $A$ is at most one and that of
$B$ at most two. Thus $a+b-2$ and $c+h-2$ must each be at most
$j$. By the total power condition these are precisely the two
strict inequalities
$$
                     f+c+h>q,\qquad f+a+b>q.
$$
Consequently a low incident sum at either endpoint of the
half-integral edge forces a zero cubic channel. A low incident
sum elsewhere need not.

To test the converse multiply the degree-$j$ coefficient by
$2^j j!$ and denote it by $D_j$. Logarithmic differentiation gives
$$
 D_{-1}=0,\quad D_0=1,\qquad
 D_j=(2j-2n-1)A D_{j-1}
             +4(j-1)(j-1-2n)B D_{j-2}.
$$
The [replay](odd.py) uses these integer polynomials and checks
all 56,189 orbits through $q=25/2$ against the triangular
recurrence. The [table](odd.json) gives 22,587 negative,
9,199 zero and 24,403 positive cubic coefficients.
Of the zeros, 9,177 are forced by an endpoint. The other 22
are listed in full. There are eighteen at $17/2$ and four at
$23/2$. Thus the converse holds at every smaller half-integer
power through $15/2$ and first fails at $17/2$.

~~~sh
python3 -B odd.py | cmp - odd.json
~~~
