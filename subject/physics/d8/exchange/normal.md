# The normal heat integral

Use the [disk currents](disk.md) $\Phi_r$ with $r=1,\ldots,4$.
For compactly supported smooth tangential inputs let
$\Phi$ be the sum of $d_{r-1}\Phi_r$ over these four disk
arities. Write $\Phi(t)$ for its tangential heat evolution.
Let $D^*_\parallel$ be the tangential gauge-fixing operator of
[the nine-dimensional action](../../ninedim/NINEDIM.md).
On the normal line take
$$
 k_t(y)=\frac{e^{-y^2/(4t)}}{\sqrt{4\pi t}},\qquad
 F_t(y)=\int_{-\infty}^y k_t(v)\,dv .
$$

## Operator order

Use $K_t$ for the identity heat kernel in the bulk. The marked
closed edge uses the kernel $\partial_\Omega K_\epsilon$.
For the integrated edge take the order
$\partial_\Omega(D^*_\parallel-\iota_{\partial_y}\partial_y)K_t$
in the definition under “Regularization” in
[Costello–Li](https://arxiv.org/abs/1505.06703), with the real
direction added. Here $\iota_{\partial_y}$ contracts $dy$.
The later coordinate display in that paper writes the opposite
order of the two odd operators. Interchanging them reverses a
propagator. The marked three-disk amplitude contains two
propagators. For the single exchange and the background keep the
first order consistently.

On the wall source $dy\,\delta(y)J$ with
$\partial_\Omega J=\Phi$, the marked and integrated edges give
respectively
$$
 \begin{aligned}
 &-dy\,k_\epsilon(y)\Phi(\epsilon),\\
 &\int_\epsilon^L\left(
    -k_t'(y)\Phi(t)-dy\,k_t(y)D^*_\parallel\Phi(t)
 \right)dt .
 \end{aligned}
$$
In the second line the normal contraction removes $dy$ before
the divergence acts. The tangential term uses
$\partial_\Omega D^*_\parallel=-D^*_\parallel\partial_\Omega$.
The coefficient signs, including the Berezin extractions, are
checked by [expanding the diagonal](signs.py). Differentiating
the coefficients of the last line in the free complex gives the
negative of the difference of the two marked endpoints. Equivalently
the commutator on functions with the even contraction operator gives
the lower minus upper marked contraction. In these unshifted even
closed-field coordinates the free differential on a field insertion
acts by the spacetime differential.

## Ordinary graph and graph with one marked edge

Write $\operatorname{Tr}_X$ for top polyvector extraction followed
by integration on the wall. At a cubic vertex exactly one $dy$
can occur. Completing the real Gaussian for times $a,b,c>0$ gives
$$
 \begin{aligned}
 \int_{\mathbb R} k_a k_b' k_c'\,dy
 &=\frac1{4bc(4\pi)^{3/2}\sqrt{abc}}
   \int_{\mathbb R} y^2
    e^{-(1/a+1/b+1/c)y^2/4}\,dy\\
 &=\frac{a}{8\pi(ab+bc+ca)^{3/2}} .
 \end{aligned}
$$
For **three ordinary propagators**, the exact amplitude at
cutoffs $\epsilon,L$ is therefore
$$
 -\frac g2 \int_{[\epsilon,L]^3}
 \frac{a\,da\,db\,dc}{8\pi(ab+bc+ca)^{3/2}}
 \operatorname{Tr}_X\!\left((D^*_\parallel\Phi(a))\Phi(b)\Phi(c)\right).
$$
The $1/2$ is $3/3!$. The remaining tangential top coefficient is
even, so the displayed minus from the $dy$ term persists.
Its local limit is zero. For the **master equation** replace one
edge by the marked kernel and sum over the choice. The tangential
top coefficient is now odd, reversing the $dy$ sign. The answer is
$$
 +\frac g2\int_{[\epsilon,L]^2}
 \frac{\epsilon\,db\,dc}{8\pi(\epsilon b+b c+c\epsilon)^{3/2}}
 \operatorname{Tr}_X\!\left(\Phi(\epsilon)\Phi(b)\Phi(c)\right).
$$
These formulas concern the ordinary symmetric heat propagator.

To evaluate the scalar integrals, first observe
$$
 h(y)=-\int_\epsilon^L k_t'(y)\,dt=F_\epsilon(y)-F_L(y)
$$
by $\partial_t F_t=k_t'$. The last two integrations in either
formula reduce to $\int k_a h^2\,dy$. For any $s,t>0$,
$$
 \int_{\mathbb R}k_a(y)
 \left(F_s(y)-\tfrac12\right)\left(F_t(y)-\tfrac12\right)dy
 =\frac1{2\pi}\arcsin\frac{a}{\sqrt{(a+s)(a+t)}} .
$$
Indeed with independent real Gaussians of variances $2a,2s,2t$,
take the differences of the first with each of the other two.
The integral is a quarter of the mean product of their signs.
The two normalized linear functionals of standard Gaussians
have cosine $a/\sqrt{(a+s)(a+t)}$. In their plane the signs
disagree on a fraction equal to the angle divided by $\pi$.
Alternatively the mixed derivative in $s,t$ is precisely the
Gaussian above and both sides tend to zero if either time tends
to infinity.

At $a=\epsilon$, substituting $s,t=\epsilon,L$ and subtracting
the cross terms gives in the limit $\epsilon\downarrow0$ at
fixed $L$,
$$
 \lim_{\epsilon\downarrow0}\int k_\epsilon h^2\,dy
 =\frac{\arcsin(1/2)}{2\pi}
 =\int_0^1(u-\tfrac12)^2\,du=\frac1{12}.
$$
For the unmarked integral put $x=\sqrt{a/L}$. After the same
lower-cutoff limit its scalar factor is
$$
 L\int_0^1 2x\left(
 \frac14-\frac{\arctan x}{\pi}
 +\frac{\arcsin(x^2/(1+x^2))}{2\pi}
 \right)dx
 =L\left(\frac{3-\sqrt3}{2\pi}-\frac1{12}\right).
$$
The two nonconstant primitives of $2x$ times the inverse
trigonometric functions are $(1+x^2)\arctan x-x$ and
$x^2\arcsin(x^2/(1+x^2))-\sqrt{1+2x^2}+2\arctan\sqrt{1+2x^2}$.

Tangential heat evolution tends to the identity uniformly for
$0\le t\le L$ as $L\downarrow0$ in the required smooth norms.
One can bound the integrated product by one $L^1$ norm and
two supremum norms, also with the one indicated derivative.
The positive scalar integrals just evaluated bound the errors.
Consequently the **local marked graph** is
$$
 \boxed{\frac{g}{24}\operatorname{Tr}_X(\Phi^3)}.
$$

## Changing the boundary values

For a disk with $r$ open legs add $\sigma_r/2$ to the
undifferentiated normal response $h$, with
$\sigma_4=-\sigma_1,\ \sigma_3=-\sigma_2$. This specifies two
independent constant solutions on the normal line. At finite
cutoff one can use the added term $\sigma_r\Phi_r(L)/2$
with the same disk coefficient. It is a separate homogeneous
contraction, left out of the scale integral. It is closed under
the summed free differential. The normal map integrates the
$dy$ component to a constant, the tangential heat operator
commutes with the free differential and the holomorphic
divergence squares to zero. The map on the two ends is symmetric
because for odd disk sources integration by parts gives
$$
 \operatorname{Tr}_X(J_i\partial_\Omega J_j)
 =-\operatorname{Tr}_X(J_j\partial_\Omega J_i)
$$
and opposite ends have complementary arities $r,5-r$.
The normal line has no decay condition on the added constant.
A choice of boundary data here changes the effective wall action.

In an integral containing $k_\epsilon(y)dy$, set
$z=F_\epsilon(y)-1/2$. At fixed $-1/2<z<1/2$,
$F_L(y)\to1/2$ as $\epsilon\downarrow0$.
All factors are bounded. Thus the limiting scalar response for
a leg of arity $r$ is $z+\sigma_r/2$. For the three arities
$r_1,r_2,r_3$ summing to eight, marking an edge differentiates
the corresponding factor. Their sum is
$$
 \begin{aligned}
 &\int_{-1/2}^{1/2}\frac{d}{dz}
      \prod_{i=1}^3(z+\sigma_{r_i}/2)\,dz\\
 &\hspace{1em}=\frac14(1+
       \sigma_{r_1}\sigma_{r_2}+
       \sigma_{r_2}\sigma_{r_3}+
       \sigma_{r_3}\sigma_{r_1}).
 \end{aligned}
$$
The order of limits and uniform convergence above apply also
to the terms with added constants.

## Rank term

The [rank background](disk.md#what-fixes-the-relative-couplings)
uses no open legs. It has two different contributions. At the
cubic with one background, the marked kernel may hit either
four-field source. Also the free variation of the background
cubic has two ordinary propagators. For the sharp step at zero
let $n_{\rm L}$ be the flux to the left. Relative to
$g q d_3^2\operatorname{Tr}_X(\eta_1\eta_2\eta_3\eta_4\Phi_4^2)/2$
the sum of the scalar factors is
$$
 \begin{aligned}
 &2\int_{-1/2}^{1/2}
 (n_{\rm L}+N\mathbf1_{\{z>0\}})(z-\sigma_1/2)\,dz
 + N(-\sigma_1/2)^2\\
 &=\frac{N(1-\sigma_1)^2-4n_{\rm L}\sigma_1}{4}.
 \end{aligned}
$$
In the second term $h(0)=0$ at every pair of positive cutoffs.
Equivalently, for a smooth transition $\nu(z)$ with the given
endpoints the integrand including both terms is
$\frac{d}{dz}\big(\nu(z)(z-\sigma_1/2)^2\big)$. The same formula
holds for a bounded monotone transition shrinking to zero in
physical distance. At fixed $L$, integration by parts against
the transition measure leaves errors bounded by integrals of
$|F_L(y)-1/2|$ against that measure and $k_\epsilon\,dy$.
Both concentrate at zero. The value of the flux used in a
separate single-trace **wall vertex** has not entered this
calculation.

[Exact integral and interpolation checks](heat.py).
