# The scalar quantum master equation at all orders

Take the [five-dimensional kernel](reduction.md) with the same orientation, loop coefficient and skew cubic. Use the [normal invariants](README.md) $d=-\operatorname{tr}M^2/2$ and $V=(\operatorname{tr}M^3)^2$, and put $s=\lambda g$ as in the reduction. In the translation-invariant cubic sector there is a unique series
$$
 F(x)=\sum_{\substack{k\ge0\\\mathrm{curvature\ orders}}}s^k c_k x^{2k+1},
 \qquad c_0=1,\qquad c_1=d ,
$$
solving the scalar equation. Each $c_k$ is a polynomial in $d,V$ with monomials $d^{k-3j}V^j$, $0\le 3j\le k$. The coefficients are given by finite graph integrals. The recursion below uses **one cubic soft coefficient at each order**, independently of the number of four-momentum invariants.

This is an existence and uniqueness result in the reduced theory. Any simultaneous eleven-dimensional solution with the [specified derivative bounds](../README.md#orders-and-the-remaining-group) must restrict to this series. The converse would require solving the unrestricted Ward equations.

## The scalar equation

A scalar odd field in two holomorphic and one topological dimensions has an even contraction of two letters and odd cubic density. On three conserving momenta take the alternating cubic $F([p,q])$, the two-dimensional area being $[p,q]=p_wq_z-p_zq_w$. Cyclicity follows from conservation. Every monomial is a local bidifferential operator contracted with the third field. Conversely a translation-invariant, $SL_2$-invariant alternating cubic of the displayed degree is determined by this scalar. Indeed there are only two independent momenta and their only invariant generator is the area.

With $x=[01],y=[12],z=[20]$ as in the [Jacobi calculation](README.md#the-two-loop-correction-to-jacobi), denote by $\mathcal O_{2r}(F)$ the sum of (1) of the [reduction](reduction.md) at $2r$ loops with its explicit power $(384Vs^3/\pi)^r$ omitted. The equation on four conserving momenta is
$$
 \sum_{\mathrm{cyclic}\ (x,y,z)}F(x)F(y-z)
 +\sum_{\substack{r\ge1\\\mathrm{loop\ pairs}}}
 \left(\frac{384Vs^3}{\pi}\right)^r\mathcal O_{2r}(F)=0 .         \tag{1}
$$
For $n=2r$ loops the $2n+2$ cubics and $3n+1$ contractions leave four fields. Odd loops vanish by the real Pfaffian. Each kernel has degree $n$ in each of the two momentum coordinates by the [degree rules](../../../../../subject/foundations/bv/marked/anomalies.md#fixed-action). Thus in area units every order-$k$ contribution has degree
$$
 n+(2n+2)+2(k-3r)=2k+2 .
$$
At given $k$, $3r\le k$ and there are finitely many terms. The $V$ factor per loop pair gives the stated monomial rule by induction.

Suppose (1) holds below order $k\ge2$. With $c_k$ temporarily zero, its order-$k$ coefficient $C$ is an alternating $SL_2$-invariant polynomial. It is closed under the classical Poisson differential. Indeed the [integrated curvature identity](../../../../../subject/foundations/bv/marked/#order-by-order-anomaly-classes) applies since $D=3$, vertex parity is odd and contraction parity even. The positive-cycle kernel normalization signs for two successive even loop orders multiply, by the [graph identity](../../../../../subject/foundations/bv/BV.md). The extra scalar factors in (1) multiply as well. Every term with a lower-order curvature vanishes, leaving precisely
$$
 \sum_{\substack{0\le i<j\le4\\\mathrm{pairs\ of\ waves}}}
 (-1)^{i+j}[p_i,p_j]\,
 C(p_i+p_j,p_0,\ldots,\widehat p_i,\ldots,\widehat p_j,\ldots,p_4)=0.
                                                               \tag{2}
$$
The hats omit the two original slots and $\sum_{\substack{i\\\mathrm{five\ waves}}}p_i=0$. These are identities of integrated local symbols modulo total derivatives. For three inputs the same differential of the cubic with multiplier $x^{2k+1}$ gives the change of the first term of (1), up to the overall differential sign. This change is closed by Jacobi.

## Detecting a closed symbol by one coefficient

The three determinants $x,y,z$ generate the invariants of three planar momenta, freely. For $t=(y,z,x,0)$ the adjacent transpositions of the four waves permute the entries of $t$ followed by a common sign reversal and translation. For example exchanging the last two sends $t$ to $(x-y,x-z,x,0)$. Since $2k+2$ is even, $C$ is an alternating polynomial on the four entries modulo translation. It is divisible by $\prod_{i<j}(t_i-t_j)$. Thus every slot vanishes through second degree when its momentum tends to zero and another slot restores balance. At $p_0=0$ the cubic coefficient is a scalar multiple of
$$
 xz(z-x)y^{2k-1}.
$$
Indeed three factors of the Vandermonde already give $xz(z-x)$, and after removing them set $x=z=0$ in all remaining factors.

Changing $c_k$ by one changes (1) at this order by
$$
 J_{1,2k+1}=\sum_{\mathrm{cyclic}\ (x,y,z)}
 \left(x(y-z)^{2k+1}+x^{2k+1}(y-z)\right).
$$
Its cubic term is $\binom{2k+1}{2}xz(z-x)y^{2k-1}$ by the binomial theorem. Hence there is exactly one choice killing the cubic term. It remains to show that this kills the complete polynomial.

Let $B(v;p,q)=C(v,p,q,-v-p-q)$ for the **adjusted** closed coefficient. Assume it vanishes through degree $h\ge3$ in $v$ for arbitrary $p,q$. In (2) use the list
$$
 u,\ v,\ p,\ q,\ -u-v-p-q
$$
and take bidegree $(3,h)$ in $u,v$. Every fusion except $(u,v)$ leaves an unmerged soft slot of degree at most $h$. Its contribution vanishes even when one of the other arguments varies, because all lower coefficients vanish identically in the other arguments. Writing $B_{h+1}$ for the part of degree $h+1$ in the first argument, this leaves
$$
 [u,v]\,\big[B_{h+1}(u+v;p,q)\big]_{(2,h-1)}=0 .
$$
Cancel $[u,v]$ in the polynomial ring **before** setting $v=u$. Homogeneity gives
$$
 \binom{h+1}{2} B_{h+1}(u;p,q)=0 .
$$
Starting at $h=3$ proves the claim to every degree. In particular there is no remaining compatibility test on generic momenta. This argument also shows that any closed four-input coefficient at these degrees is a classical boundary.

## Recursion

Take
$$
 p_0=(-2\tau,-\tau),\qquad p_1=(1,0),\qquad p_2=(0,1),\qquad
 p_3=-p_0-p_1-p_2.
$$
Then $(x,y,z)=(\tau,1,2\tau)$. The tree part becomes
$$
 F(\tau)F(1-2\tau)+F(1)F(\tau)+F(2\tau)F(\tau-1).
$$
Its cubic Taylor coefficient is $F''(1)-6sdF(1)$. All substitutions are coefficientwise in $s$. Thus
$$
 \boxed{\displaystyle
 2k(2k+1)c_k=6d\,c_{k-1}-
 [s^k\tau^3]
 \sum_{\substack{1\le r\le\lfloor k/3\rfloor\\\mathrm{loop\ pairs}}}
 \left(\frac{384Vs^3}{\pi}\right)^r\mathcal O_{2r}(F).}          \tag{3}
$$
Here $[s^k\tau^3]$ extracts the indicated coefficient. The loop term uses only $c_0$ through $c_{k-3}$. At $V=0$ the result is $6^k d^k/(2k+1)!$, as found independently from [the Hodge solution](../rank-four/hodge/). At first degree in $V$ only the two-loop kernel with the Moyal series on every vertex enters. The [reduced integral](theta.md) gives that entire sector. At $V^2$ the first four-loop input is needed at order six.

The elimination in (2) was checked independently by `m5_sign_audit`.
