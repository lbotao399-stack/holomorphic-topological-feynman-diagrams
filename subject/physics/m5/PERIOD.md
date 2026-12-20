# Adjacent screening periods and removable collisions

Independent calculation by Codex `tensor_transfer`. Use the [charged fields and ordered products](screening.md). Write $N=Q_5\ge2$, $n=N-1$, and let $V_i$ carry charge $c\alpha_i=c(e_i-e_{i+1})$ in the sheet metric, with $c\ne0$. Use $d=c-\kappa/c$, $\nu=c^2/\kappa$, $\theta=1-\nu$, and assume $\ell=1-N\theta$ is an integer at least two with $\theta$ nonintegral. Here $(e_j)^a$ is the sheet basis vector of [the charge calculation](M2_CHARGE.md), with the brane-space slot suppressed in sums of charges. For the input state of momentum $p=-c(e_1-e_N)$ the output momentum is zero.

## Measure and orientation

Set $z_{n+1}=0$, $z_1=z$ and $z_i=z(t_i+\cdots+t_n)$ with $t_1+\cdots+t_n=1$. For the radially ordered product $V_1(z_1)\cdots V_n(z_n)|p\rangle$ begin with $z>0$ and all gaps $t_i>0$. Nonzero pairings give the scalar factor
$$
 z^{-\nu}\prod_{j=1}^n(z_j-z_{j+1})^{-\nu}
     = z^{-\ell-n}\prod_{j=1}^n t_j^{\theta-1}.
$$
The last gap and the first factor are both present for $N=2$. The remaining factor is the creation exponential
$$
 \exp\left[
 \frac c\kappa
 \sum_{\substack{r\ge1\\\mathrm{oscillator\ modes}}}
 \frac1r\sum_{\substack{1\le i\le n\\\mathrm{roots}}}
 z_i^r(J_{i,-r}-J_{i+1,-r})
 \right]|0\rangle .
$$
Each fixed output coefficient extends through every additional collision. In particular the bare product can be integrated where only $z=0$ and the individual gap divisors are removed.

Take $t_n$ dependent. Write $\Omega_n=\prod_{j=1}^n t_j^{\theta-1}\,dt_1\wedge\cdots\wedge dt_{n-1}$. The wedge Jacobian is
$$
 dz_1\wedge\cdots\wedge dz_n
   =(-1)^{n-1}z^{n-1}dz\wedge dt_1\wedge\cdots\wedge dt_{n-1}.
$$
The contours below use positive $dt_1\wedge\cdots\wedge dt_{n-1}$ orientation. Include $(-1)^{n-1}$ when pairing them in that order with the original wedge. The outer circle is counterclockwise with residue factor $1/(2\pi i)$. It extracts $[z^\ell]$.

## Compact cycle on the domain of the bare integrand

For $0<\varepsilon<1/n$ and $a\notin\mathbb Z$ let $C(a)$ be the oriented interval $[\varepsilon,1]$ plus $1/(e^{2\pi i a}-1)$ times the positively oriented circle of radius $\varepsilon$ starting at $\varepsilon$. Transport the real initial branch of the power $s^{a-1}$. The interval contributes $[1]-[\varepsilon]$ to its boundary, and the weighted loop contributes $[\varepsilon]$. Hence $\partial C(a)=[1]$.

In the variables $s_1,\ldots,s_n$ push forward only
$$
 (-1)^{n-1}\partial(C(\theta)^{\times n}),\qquad
 S=s_1+\cdots+s_n,\qquad t_i=s_i/S .
$$
Every top face has $s_k=1$ for some $k$, so $\operatorname{Re}S\ge1-(n-1)\varepsilon>0$. The branch of $S^{-n\theta}$ is single valued there. The formal product's interior need not avoid $S=0$. Its boundary is a closed chain before projection, and the map with this branch is defined on its support. On $s_k=1$ the wedge Jacobian in ascending remaining coordinates is $(-1)^{n-k}S^{-n}$, cancelling the signs $(-1)^{n-1}(-1)^{k-1}$. On positive faces, the largest $t_k$ determines the face uniquely off ties.

Changing $\varepsilon$ sweeps a loaded homology with the same face cancellations. For $\operatorname{Re}\theta>0$ away from integral monodromy, loop contributions tend to zero with $\varepsilon$, leaving the ordinary simplex integral. The integral over the compact chain is meromorphic in $\theta$ and the simplex integral follows by substituting $s_j=S t_j$ into the product of Euler gamma integrals. Thus for nonnegative integer exponents $m_i$ with $|m|=m_1+\cdots+m_n$,
$$
 \int t_1^{m_1}\cdots t_n^{m_n}\Omega_n
 =\frac{\prod_{i=1}^n\Gamma(\theta+m_i)}{\Gamma(n\theta+|m|)} .
$$
At the stated target $n\theta=1-\ell-\theta$ is nonintegral. The constant period is finite and nonzero. Dividing by it gives $\prod_i(\theta)_{m_i}/(n\theta)_{|m|}$, with $(a)_r=a(a+1)\cdots(a+r-1)$ and $(a)_0=1$. When $n=1$ use the point $t_1=1$.

A direct reduction uses the tangent derivative $D_{jk}=\partial_{t_j}-\partial_{t_k}$ on $\sum_{\substack{1\le i\le n\\\mathrm{gaps}}}t_i=1$. With $\iota$ denoting contraction into a differential form and $t^m=\prod_i t_i^{m_i}$,
$$
 \mathrm d\iota_{D_{jk}}(t_jt_k t^m\Omega_n)
  =[(\theta+m_j)t_k-(\theta+m_k)t_j]t^m\Omega_n .
$$
Summing over $k\ne j$ gives $[(\theta+m_j)-(n\theta+|m|)t_j]t^m\Omega_n$. Every polynomial reduces to its normalized moment modulo exact forms with no further collision poles.

## When every insertion must remain distinct

For $k\theta\notin\mathbb Z$ for $1\le k<n$, partition the real simplex into decreasing orders of the $t_i$. For each permutation $\sigma$ set
$$
 s_{\sigma(1)}=1,\qquad s_{\sigma(j+1)}=u_1\cdots u_j,\qquad
 S=s_1+\cdots+s_n,\qquad t_i=s_i/S .
$$
Use $C((n-j)\theta)$ in each $u_j$, summing these products over permutations with signs $(-1)^{n-1}\operatorname{sgn}\sigma$. The pullback of $\Omega_n$ is
$$
 (-1)^{n-1}\operatorname{sgn}\sigma\ S^{-n\theta}
 \prod_{j=1}^{n-1}u_j^{(n-j)\theta-1}\,du_1\wedge\cdots\wedge du_{n-1}.
$$
The faces $u_j=1$ cancel between adjacent transpositions, including the transported branches. In any nonempty subset sum of the $s_i$ factor out its first entry in this ordering. The bracket is $1$ plus at most $n-1$ products of consecutive $u_j$. Each such product is nonnegative real or has modulus at most $\varepsilon$. The bracket has positive real part. No subset sum vanishes. In particular all $z_i$, including $0$, are distinct. The same shrinking and continuation give the same moments as above.

Conversely suppose $k\theta=-h$ with $2\le k<n$ and $h$ a positive integer. On the complement of the additional diagonal $u=t_1+\cdots+t_k=0$, set $v_i=t_i/u$ for $i\le k$. The density separates as
$$
 \Omega_n=\Omega_k(v)\wedge
 u^{k\theta-1}\left(\prod_{j=k+1}^n t_j^{\theta-1}\right)
 du\wedge dt_{k+1}\wedge\cdots\wedge dt_{n-1}.
$$
The second factor is closed, with $t_n=1-u-t_{k+1}-\cdots-t_{n-1}$. In the first factor the reduction above exhibits
$$
 [(\theta+r)v_1^r-(k\theta+r)v_1^{r+1}]\Omega_k
$$
as exact for each integer $r\ge0$. Start at $r=h$ and descend to zero. Since $\theta+r\ne0$, $\Omega_k$ is exact. Every closed twisted period of the constant density on this smaller domain vanishes. The original product has a removable collision at $z_1=z_{k+1}$, which the first construction allows. A cycle avoiding it cannot yield the same state, since the first sheet's single oscillator of level $\ell$ detects the constant moment.

Thus the specified state admits the stronger distinct-point contour precisely when $\gcd(N,\ell-1)=1$. Otherwise $k=N/\gcd(N,\ell-1)$ has $2\le k<n$ and $k\theta$ is a negative integer.

## Singular modes

For a commuting parameter $\xi$, let $U_s(w)$ be the coefficient of $\xi^{N-s}$ in
$$
 :\!\prod_{j=1}^N(\xi+d\partial_w+J_j(w))\!:\,1 ,
 \qquad
 U_s(w)=\sum_{\substack{m\in\mathbb Z\\\mathrm{modes}}} U_{s,m}w^{-m-s}.
$$
The factors have increasing sheet order from left to right. Differentiation acts to the right. In the adjacent pair the contraction with $V_i(z_i)$ is, modulo regular terms,
$$
 :\!\left[
 -\frac{c(J_i-J_{i+1})(w)}{w-z_i}
 +\frac{dc-c^2}{(w-z_i)^2}\right] V_i(z_i)\!:
  =-\kappa\partial_{z_i}\frac{V_i(z_i)}{w-z_i}.
$$
Here $dc-c^2=-\kappa$ and $\kappa\partial V_i=c:(J_i-J_{i+1})V_i:$. Put the right-hand primitive between all the other factors. They have no contraction with $V_i$, and $\partial_w$ preserves regular Taylor series. Coefficient extraction and $\operatorname{Res}_{w=z_i}w^{m+s-1}$ commute with $\partial_{z_i}$, the moving-centre correction being a residue of a $w$ derivative. Hence each commutator with $U_{s,m}$ is a $z_i$ derivative. In a product of screenings this statement gives an exact top form on the distinct-point domain, including all rational Wick contractions of the primitive with the other insertions. Some of those contractions can have poles on the extra diagonals. Applying Stokes there directly to the first cycle would be unjustified.

For the continuation fix $c\ne0$ and $\ell$, varying $\kappa=c^2/(1-\theta)$ and $d=c-\kappa/c$. With $\omega_1=e_1-(e_1+\cdots+e_N)/N$ take
$$
 p(\theta)=-c(e_1-e_N)+\frac{\kappa}c(1-\ell-N\theta)\omega_1.
$$
Only the first screening sees the added term, since $\langle\alpha_i,\omega_1\rangle=\delta_{i1}$. The added power $z^{1-\ell-N\theta}$ keeps the total scalar power at $z^{-\ell-n}$ throughout. Thus the outer circle is closed, including for the mode primitives with their additional integral powers. For generic $\theta$ use the distinct-point contour. Twisted Stokes transports every $U_{s,m}$ through the product period. For $m>0$ the incoming vector is annihilated, and for $m=0$ it has eigenvalue $u_s(p(\theta))$. These eigenvalues follow by applying the ordered product with $J_j(w)$ replaced by $p_j/w$ to $w^{\lambda/d}$:
$$
 \prod_{j=1}^N(\lambda+p_j-d(N-j))
  =\sum_{\substack{0\le s\le N\\\mathrm{Miura\ coefficients}}}
    u_s(p)\prod_{a=0}^{N-s-1}(\lambda-ad),\qquad u_0(p)=1 .
$$
After division by the constant period all level-$\ell$ coefficients are rational in $\theta$ in the creation-mode basis. So are the mode actions in the output momentum $p(\theta)+c(e_1-e_N)$. The target has no denominator zero. The identities therefore hold there on the state $|\chi\rangle$ from the first compact cycle, even if the second chain has poles:
$$
 U_{s,m}|\chi\rangle=0\quad(m>0),\qquad
 U_{s,0}|\chi\rangle=u_s(-c(e_1-e_N))|\chi\rangle .
$$
The first current obeys $J_{1,\ell}|\chi\rangle=c|0\rangle$, by the sole factor $z_1^\ell=z^\ell$ for its level-$\ell$ creator. This proves nonvanishing and excludes Heisenberg highest weight. The centre current has zero charge and no created component. In the stress tensor of [the ordered product](screening.md) the incoming dimension is $\nu+(N-1)(\nu-1)=\ell$. The [local residue](chain.md) places this state in the ordinary Miura vacuum algebra and its radical.

## Exact replay

Set $r_i=t_i+\cdots+t_n$ and $A_j=a_j+\cdots+a_n$ for nonnegative integer powers $a_i$, with $A_{n+1}=0$. The normalized moment is
$$
 \left\langle\prod_{i=1}^n r_i^{a_i}\right\rangle
 =\frac{\prod_{j=2}^n((n-j+1)\theta+A_{j+1})_{a_j}}{(n\theta)_{A_2}} .
$$
Indeed $r_1=1$ and, for positive $\theta$, the change to $r_j/r_{j-1}$ for $j\ge2$ gives the product of beta moments $((n-j+1)\theta)_{A_j}/((n-j+2)\theta)_{A_j}$. Cancel consecutive factors before specialization. For $n=1$ the moment is one.

Run `python3 -IB period.py | cmp - period.log`. The replay uses rational arithmetic. It compares this evaluation with direct gap expansion, checks both chart Jacobians, and acts on the resulting oscillator polynomials in descending sheet order. For the suffix of spin $s$ and output oscillator weight $a$, the line power is $a-\ell-s$. The derivative multiplies by $d(a-\ell-s)$, the current multiplies by a creator or differentiates with respect to that sheet's oscillator, and the zero mode acts by the output momentum. Final weight $a\le\ell$ tests mode $\ell-a$. Higher positive modes vanish by grading. The zero-mode values are extracted independently by finite differences of the indicial polynomial. Reversing $d$ fails the comparison in every tested case.
