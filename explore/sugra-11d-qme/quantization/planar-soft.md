# How many planar slots have to be tested?

Consider the [translation-reduced symbols](planar-six.md#the-symbol-with-four-momenta) of the relative planar problem at positive weight $2T$. There are $h\ge3$ positive momenta after the two translations, so the cohomology degree is $h+2$. For a conserving polynomial $f$ representing a cocycle, keep only the cubic Taylor coefficient in the first momentum about zero. Any one of the other momenta may absorb the change in total momentum, since all lower Taylor coefficients vanish.

**If $T>h(h-5)/2$, this coefficient determines the entire cocycle.** This is injectivity on cocycles on the translation row. For vanishing of cohomology one must still compare their images with those of the boundaries. At degree seven it holds for every positive $T$, and at degree eight for $T\ge4$.

Write the momenta as $p_i=(x_i,y_i)$ with $p_h=-\sum_{i<h}p_i$. A determinant polynomial has degree $T+h+1$ in the $y$ variables, since every determinant has one $y$. Suppose the cubic coefficient is zero. In the positive bracket on $h+1$ momenta insert $u w$ first, where $w$ is a constant plane vector, and compensate at $p_h$. In each pair omitting the first momentum the remaining symbol is divisible by $u^4$. The other terms have the same sign after returning the fused momentum to its place. For $i<h$ their arguments replace $p_i$ by $p_i+u w$. For $i=h$ the compensator is restored and there is no derivative. Taking the $u^3$ coefficient gives
$$
 \sum_{i<h} [w,p_i]\,\partial_{p_i,w}^{\,2} f=0 ,
$$
where $\partial_{p_i,w}$ is the directional derivative with $p_h$ dependent.

The same identity holds at every derivative order $r\ge1$. At order one it is the infinitesimal shear invariance. For higher orders use the operators on a single independent momentum $(x,y)$ given by
$$
 P(\xi,\zeta)\longmapsto
     y P_\xi(\partial_x,\partial_y)-x P_\zeta(\partial_x,\partial_y)
$$
and sum them over the $h-1$ independent momenta. This is the Fourier transform of a Hamiltonian vector field up to a common sign. In fact commuting derivatives past the linear coefficients gives the same operator applied to the Poisson bracket, up to that sign. The powers of linear forms span the cubics, so the second derivative identity gives all cubic Hamiltonians. Bracketing the cubics with every form of degree $j\ge3$ spans degree $j+1$. The map is equivariant to the irreducible binary forms of degree $j+1$ and is nonzero on $\xi^3,\zeta^j$. This proves the assertion by induction.

Now take $w=(0,1)$ and fix the $x_i$ for $i<h$ generically so that no nonempty subset sum vanishes. In the $h-1$ variables $t_i$ consider
$$
            \sum_{i<h} x_i t_i^r,\qquad r=1,\ldots,h-1.
$$
Their only common zero is zero. Indeed group equal nonzero $t_i$ and use the first as many equations as there are groups. The resulting Vandermonde matrix times an invertible diagonal matrix forces every grouped sum of $x_i$ to vanish. The polynomials are thus a regular sequence, since they form a homogeneous system of parameters in a polynomial ring. Its quotient has Hilbert series
$$
         \prod_{r=1}^{h-1}(1+z+\cdots+z^{r-1}).
$$
By the differential identities, every polynomial in this ideal annihilates $f$ under $t_i=\partial_{y_i}$. Hence $f$ has $y$ degree at most $(h-1)(h-2)/2$, exactly the top degree of the quotient. Comparing with $T+h+1$ proves the claim for generic $x_i$ and then identically.

## A smaller test for five positive slots

At $h=5$ set $d=T+6$. Use the four hard momenta $p,q,r,s$ with sum zero and the three invariants
$$
 x=[p,q],\quad y=[p,r],\quad z=[q,r].
$$
It suffices to keep the single polynomial
$$
 A(x,y,z)=[u^3] f(up,p,q,r,s-up).
$$
Indeed for the cubic form in the first momentum this gives its value at $p$. Alternation gives its values at $q,r,s$ as well. The four projective points are generically distinct and determine a binary cubic. Moreover
$$
                     xy(x+y)\quad\text{divides }A.
$$
For this it suffices to prove that every cocycle vanishes when three momenta are collinear.

Write that restriction as
$$
 f(ap,bp,cp,r,-(a+b+c)p-r)=[p,r]^d F(a,b,c).
$$
Here $F$ is alternating, homogeneous of degree $d$ and divisible by $(abc)^3$. Swapping the last two momenta proves $F=0$ at even $d$. Suppose $d$ is odd. Normalize $[p,r]=1$ and take $q=t p+xr$. Write
$$
 G(a,b;x,t)=f(ap,bp,q,r,-(a+b)p-q-r).
$$
In particular $G(a,b;0,t)=F(a,b,t)$. Apply the bracket to
$$
 ap,\ bp,\ cp,\ q,\ r,\ -(a+b+c)p-q-r .
$$
The three pairs among the collinear momenta have zero determinant. In the three pairs among the last three momenta the remaining symbol is $F(a,b,c)$ times a determinant power depending on $x$ alone. The prefactor determinant is affine in $t$. The remaining nine terms, up to common sign, are the cyclic sum over $a,b,c$ of
$$
 c\left[x\big(G(a,b;x,t+c)-G(a,b;x,t)\big)
        + G(a,b;x,t-cx)-G(a,b;x,t)\right].
$$
For the shift $t-cx$ use the shear fixing $p$ and carrying $r+cp$ back to $r$. Consequently the cyclic sum of
$$
        c\big(F(a,b,t+c)-F(a,b,t)-c F_t(a,b,t)\big)
$$
is affine in $t$, by taking the coefficient of $x$ at zero.

For $i,j,k\ge3$ define
$$
       Z_{ijk}=i!j!k!\,[a^ib^jc^k]F(a,b,c).
$$
Extracting $a^ib^jc^kt^{l+1}$ for $l\ge1$ gives
$$
             i Z_{i+l,j,k}+j Z_{i,j+l,k}+k Z_{i,j,k+l}=0.       \tag{1}
$$
For example the contribution from the displayed placement of $c$ has factor $\binom{k+l}{k-1}$ before applying the factorials.

Here is an elementary way to solve (1). Remove the initial degree three in each variable. Represent the alternating functional with values $Z_{i,j,k}$ on the monomials of exponents $(i-3,j-3,k-3)$ by an alternating polynomial $P$ using the tensor product of the diagonal pairings with
$$
           (t^m,t^m)=\frac{2}{(m+1)(m+2)}.
$$
If $d<9$ then $F=0$ already. Otherwise $P$ has even degree $n=d-9$. Equation (1) says that $P$ is killed by the sum in the three variables of the adjoints of $t^m\mapsto (m+3)t^{m+l}$. For $l=1,2$ the adjoints on $t^m$ give $m t^{m-1}$ and $m(m-1)t^{m-2}/(m+2)$ respectively. With $E_a=a\partial_a$ and the other Euler operators defined in the same way, this yields
$$
 (\partial_a+\partial_b+\partial_c)P=0,\qquad
 \sum_{\mathrm{cyc}} (E_b+4)(E_c+4)\partial_a^2 P=0.
$$
In the second equation multiply the adjoint identity by $(E_a+4)(E_b+4)(E_c+4)$. Translate $a,b,c$ simultaneously by $t$ and keep its linear coefficient. Since $P$ and all its derivatives are translation invariant, the terms from the Euler operators give
$-(E_a+E_b+E_c)\partial_a\partial_b\partial_c P$.
The constant parts contribute $-4(\partial_a^3+\partial_b^3+\partial_c^3)P=-12\partial_a\partial_b\partial_c P$. Hence
$$
                 (n+9)\partial_a\partial_b\partial_c P=0 .
$$
For $n<3$ alternation suffices. At $n\ge3$ the kernel on homogeneous translation-invariant polynomials is spanned by the three powers $(a-b)^n,(b-c)^n,(c-a)^n$. Indeed these are independent, and in two independent difference coordinates the third derivative is a product of three nonzero directional derivatives, hence onto the polynomials of degree $n-3$. Each power has zero alternating projection at even $n$. This proves $P=F=0$.

In the definition of $A$ the three additional collinearities occur at $[p,q]=0$, $[p,r]=0$ and $[p,s]=0$. The last determinant is $-x-y$. The three linear factors are coprime in pairs, giving the divisibility asserted above.

The [replay](planar-soft.py) checks the nine cross fusions against the cyclic identity and the ranks of (1) at odd degrees through $81$. It retains the nonzero alternating line at even degree twelve as a regression test. The uniform bounds follow from the proofs above.

~~~sh
python3 -IB planar-soft.py | cmp - planar-soft.log
~~~
