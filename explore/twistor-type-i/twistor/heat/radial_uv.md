# Zero-length limit with independent cutoffs on the gauge bubble

Use the two open kernels of [the radial calculation](radial.md).
Let the two lower heat cutoffs be $A,A'\ge0$ and the upper
endpoints both infinite. Write $W_*(A,A')$ for the unshifted
supertrace in (4) there, with these two propagators. When just
one lower cutoff is zero use the single locally integrable
kernel against the smooth one. For **arbitrary smooth**
$(0,1)$ **inputs**, with the angular function $C$ there, we get
$$
 \boxed{\displaystyle
 \lim_{\substack{A,A'\to0\\A+A'>0}} W_*(A,A')
       =W_*(0,0):=\frac16\int_0^1 C(x)\,dx .}                            \tag{1}
$$
This is the ordinary angular finite value obtained by integrating
the two uncut kernels first over $x\le1-\epsilon$ then sending
$\epsilon$ to zero. In particular there is **zero extra contact
term** for the heat cutoffs in this amplitude. This does not
assert absolute integrability of the pointwise product, nor
commutation of its distributional extension with a differential.

With a common upper endpoint $L>0$ the forward value is therefore
$$
 W(0,L)=W_*(0,0)-2W_*(0,L)+W_*(L,L)
                \longrightarrow 0\quad(L\downarrow0).                  \tag{2}
$$
The mixed terms are equal by the radial formula. The same
conclusion holds if both intervals shrink to zero independently.
For $\alpha=\beta=\bar D f$, the angular primitive in
[the calculation](radial.md#two-point-functional) gives
$W_*(0,0)=\int |\bar D f|^2/18$ for **real** $f$, in probability
volume. For complex $f$ polarize the real formula complex
bilinearly. Thus on the regular input with $f=p_0p_1$,
$$
     W_*(0,0)=1/1260.
$$
In the [combined solution](forward.md#one-positive-length-solution-with-both-initial-values)
the degree-zero quadratic coefficient on that gauge test is
$-3[W_*(L,L)-2W_*(0,L)]$. Indeed the [two-edge inventory](../../../../notes/reviews/2026-12-14-bubble.md)
has either two backward lines or one forward line on $[0,\infty]$
and one backward line on $[L,\infty]$, with both placements.
The factor is the adjoint trace $-12$ divided by four.
Its exact zero-length value is therefore $\boxed{1/420}$.
This boundary value is distinct from prescribing zero quadratic
data at zero length.

## Reduction to two angular jets

Suppress the common upper endpoint $\infty$ in $B_b$ and write
$w_b=x^b(1-x)^3$. Whenever the inserts vanish sufficiently at
coincidence, taking the limit inside the integral gives (1) from
$$
       H_0^2-xH_1^2=\frac1{36(1-x)^4}.
$$
We justify this first for $C(x)=(1-x)^2D(x)$ with $D$ bounded.
The recurrence for multiplication by $x$ on $J_{b,m}$ has
coefficients on $J_{b,m+1},J_{b,m},J_{b,m-1}$ equal to
$$
 \begin{aligned}
 a_m&=\frac{(m+1)(m+4+b)}{(2m+4+b)(2m+5+b)},\\
 l_m&=\frac12\left(1+\frac{b^2-9}{(2m+3+b)(2m+5+b)}\right),\\
 r_m&=\frac{(m+3)(m+b)}{(2m+3+b)(2m+4+b)}.
 \end{aligned}                                                         \tag{3}
$$
This follows by comparing the two leading terms of Rodrigues'
formula and using the norm ratio and symmetry for the third
coefficient. Omit negative indices. The operator on expansion
coefficients for multiplication by $1-x$ is consequently
$$
 (Tu)_m=(1-l_m)u_m-a_{m-1}u_{m-1}-r_{m+1}u_{m+1}.
$$
For $u_m=v_b(m)e^{-A\nu_b(m)}$ the smooth interpolation in
$m\ge1$ has derivatives of order $j$ bounded by $K_j m^{2-j}$
uniformly for $A\ge0$, by bounding each Gaussian times a
polynomial in $\sqrt A m$. The same type of estimate with power
$d-j$ is carried by $T$ to one with power $d-2-j$ for large
$m$. In fact the rational functions $1-l_m-a_{m-1}-r_{m+1}$
and $a_{m-1}-r_{m+1}$ have orders $-2$ and $-1$ at infinity
respectively as powers of $m$, and their derivatives improve
those powers by one each time. Expand both shifts with integral
second-order remainders and differentiate under these bounded
shift integrals. In particular $Tu=O(1)$ and $T^2u=O(m^{-2})$
uniformly, with bounded initial entries.

For positive $A$, $(1-x)^2 B_b(x;A)$ therefore converges as
$A\downarrow0$ in $L^2(w_b\,dx)$ by Parseval and dominated
convergence, since the squared Jacobi norms $h_{b,m}$ are
$O(1/m)$. Its limit is $(1-x)^2 H_b$ by the moment identities
of the radial calculation, applied after two recurrences.
Furthermore $(1-x)^{3/2} B_b(x;A)$ is Cauchy in the same space.
The squared distance for two positive cutoffs is
$$
          \sum_m h_{b,m}\,(T\delta u)_m(T^2\delta u)_m
$$
with $\delta u$ the difference of their coefficient sequences.
Each term tends to zero and the bound is summable. Multiplication
by $(1-x)^{1/2}$ identifies this limit as $(1-x)^{3/2}H_b$.
Cauchy–Schwarz now allows both limits in the product with the
bounded factor $D$. Subtracting the first two Taylor terms
of $C$ leaves precisely this case.

## Low jets and all cutoff ratios

It remains to prove (1) separately with $C(x)=(1-x)^p$ for
$p=0,1$. In this section compute $W_*/6$. Let
$$
 f_{b,d,p}(m)=(-1)^b(2-\mathbf1_{d=0})v_b(m)v_b(m+d)h_{b,m+d}
    [J_{b,m+d}]\big((1-x)^{p+1}J_{b,m}\big),
$$
where brackets extract a Jacobi coefficient. The nonnegative
separations are $d=0,1,2$ by (3). Define
$$
 a=2+(b+d)/2,\quad u=m+a,\quad k=d^2-b,\qquad
       A=t(1-\eta),\quad A'=t(1+\eta).
$$
The series for $W_*/6$ is the sum over $b,d$ and $m\ge0$ of
$$
           f_{b,d,p}(m)e^{-t(4u^2+k)}\cosh(4\eta tdu).                    \tag{4}
$$
This follows by pairing orientations in the product of (2) of
the radial calculation. If exactly one cutoff is zero it follows
by the same finite recurrence and the moments of $H_b$ against
the smooth series. Thus (4) holds for $t>0,\,|\eta|\le1$.

Use (3) to write $f$ in the shifted variable as
$$
      c_3 u^3+c_1 u+\sum_j \frac{z_j}{u+y_j}.
$$
All $a+y_j$ are positive integers or positive half-integers.
The following finite calculations include signs and both
orientations. The [exact script](radial.py) and
[coefficient table](radial.json) give each partial fraction
and check the polynomial recurrence independently by integration.
Write $\Sigma$ for summation over $b,d$ in a fixed $p$ row,
including $j$ for the simple fractions. In **both** cases
$$
 \begin{aligned}
 &\Sigma c_3=\Sigma(4c_1-kc_3)=\Sigma z_j=0,\\
 &\Sigma d^2c_3=\Sigma d^4c_3=\Sigma d^2(2c_1-kc_3)=0.
 \end{aligned}                                                         \tag{5}
$$

To see exactly what survives, the Euler–Maclaurin formula gives
for positive odd $j$
$$
 \sum_{m\ge0}(m+a)^j e^{-4t(m+a)^2}
   =\frac{\Gamma((j+1)/2)}{2(4t)^{(j+1)/2}}
          -\frac{\mathcal B_{j+1}(a)}{j+1}+o(1),
$$
where $\mathcal B$ denotes Bernoulli polynomials. Indeed apply the
shifted formula at mesh $\sqrt t$ to $z^j e^{-4z^2}$, first
shifting $a$ into $(0,1]$ by deleting finitely many terms.
The shift back uses the Bernoulli difference relation.
Derivatives below order $j$ vanish at zero, and using more than
$j+1$ derivatives bounds the scaled remainder by a positive
power of $t$ times an integrable derivative norm.

For the polynomial terms of (4), the part of the hyperbolic
cosine above degree four costs $O(t)$ uniformly in $\eta$.
Indeed the remainder is bounded by a constant times
$(tu)^6 e^{8tu}$ and the remaining Gaussian sum with $u^9$
is $O(t^{-5})$ after absorbing $e^{8tu}$. The constant term
of the hyperbolic cosine gives inverse powers
$c_3/(32t^2)+(4c_1-kc_3)/(32t)$ and finite part
$$
    P=\frac{k^2c_3}{64}-\frac{kc_1}{8}
       -\frac{c_3\mathcal B_4(a)}4-\frac{c_1\mathcal B_2(a)}2.
$$
The next two terms together give
$$
    \frac{\eta^2 d^2 c_3}{8t}
    +\frac{\eta^2 d^2(2c_1-kc_3)}8
    +\frac{\eta^4 d^4 c_3}8+o(1).
$$
Thus (5) leaves only $\Sigma P$.

For the simple fractions replace all exponential factors,
including the hyperbolic cosine in (4), by $e^{-4t(m+1)^2}$.
The total cost is $O(\sqrt t)$ by the mean value bound
$K t(m+1)e^{-t(m+1)^2}$ on their differences for $0<t\le1$,
uniformly in $\eta$. By (5) we may now subtract $1/(m+1)$
inside each fraction with the common weight. The differences
are absolutely summable, giving the limit
$$
       \Sigma z_j\,L(a+y_j),\qquad
 L(v)=\sum_{m\ge0}\left(\frac1{m+v}-\frac1{m+1}\right).
$$
Here $L(1)=0$, $L(1/2)=2\log 2$ by the alternating harmonic
series, and $L(v+1)=L(v)-1/v$. The log coefficients cancel.
The resulting exact table is

| $p$ | $\Sigma P$ | $\Sigma z_j L(a+y_j)$ | sum |
|---|---|---|---|
| $0$ | $37/576$ | $-7/192$ | $1/36$ |
| $1$ | $-35/1152$ | $17/384$ | $1/72$ |

These equal $1/[36(p+1)]$ before the factor six, proving
(1) for the remaining two jets. Equation (2) uses only these
limits and the linearity of both propagator intervals.

~~~sh
python3 -B radial.py | cmp - radial.json
~~~
