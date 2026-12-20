# Checking the colour representations at every jet

Use [GRZ, Definition 2.0.5](https://arxiv.org/abs/2309.16929v3)
over the unscaled algebra and restrict to the
[regular modes](regular.md) at the end. The parameters obey
$\epsilon_3=-K\epsilon_1-\epsilon_2$.
For $[p,q]=\beta$ invertible and central put
$W_{m,n}=\operatorname{Sym}(p^m q^n)$, the average over all
orders. Let $M(X)$ be a $\mathfrak{gl}_K$ action on the colour
space with $M(1)=\epsilon_2/\beta$. It commutes with $p,q$.
We verify the action
$$
 T_{m,n}(X)=M(X) W_{m,n},\qquad t_{m,n}=W_{m,n}/\beta.
$$

## Reduction of the presentation

(A0) and (A1) hold by the trace and Lie relations. For (A2),
commuting a Weyl-ordered polynomial of degree at most two with
another is $\beta$ times the ordered Poisson bracket. Indeed,
for commuting formal coefficients $u,v,s,t$,
$$
 e^{up+vq}e^{sp+tq}
 =e^{\beta(ut-vs)/2}e^{(u+s)p+(v+t)q}.
$$
Subtract the reversed product. Only odd powers of the
alternating scalar occur. The same formula gives the second
relation of (A3).

For matrix units $E_{ij}$ put $M_{ij}=M(E_{ij})$ and write
$(M^2)_{il}$ for the ordered matrix product, summing the
intermediate matrix-unit labels. A Kronecker symbol below
tests equality of external matrix-unit labels. The first
relation of (A3) for $E_{ij},E_{kl}$ reduces exactly to
$$
\begin{aligned}
 \frac\beta2\{M_{ij},M_{kl}\}={}&
 -\frac{\epsilon_3}{2}(\delta_{jk} M_{il}+\delta_{li} M_{kj})
 -\epsilon_1\delta_{kl} M_{ij}\\
 &+\epsilon_1 M_{il}M_{kj}
 -\frac{\epsilon_1}2\big(\delta_{jk}(M^2)_{il}
                        +\delta_{li}(M^2)_{kj}\big).
                                                               \tag{1}
\end{aligned}
$$
Indeed the current bracket supplies $M([E_{ij},E_{kl}])W_{1,n}$.
Every remaining term has the common factor $n q^{n-1}$ since
the ordered weights $(r+1)/(n+1)$ sum to $n/2$ for
$0\le r<n$. Use the full inverse trace tensor $\Omega$.
The product of $(E_{ij}\otimes E_{kl})\Omega$ gives $M_{il}M_{kj}$.

For (A4) the same exponential product gives
$$
 [p^3,q^n]=3n\beta W_{2,n-1}
       +\tfrac14 n(n-1)(n-2)\beta^3 q^{n-3},\qquad n\ge3.
$$
The sum of $(r+1)(n-2-r)$ over the jets $0\le r\le n-3$
is $\binom n3$. With the full trace Casimir
$C_{\mathfrak{gl}}=\sum_{\substack{i,j=1,\ldots,K\\\mathrm{matrix\ units}}}M_{ij}M_{ji}$ the required identity becomes
$$
 \beta^2=\epsilon_1^2-\epsilon_2\epsilon_3
          -\epsilon_1\beta C_{\mathfrak{gl}}
          -\frac{\epsilon_1^2\epsilon_2}{\beta}.                  \tag{2}
$$

## Three oscillator choices

For the defining representation $M_{ij}=E_{ij}$, take
$\beta=\epsilon_2\ne0$. Then
$M_{il}M_{kj}=\delta_{lk}M_{ij}$, $M^2=K M$,
$C_{\mathfrak{gl}}=K$. Equations (1) and (2) follow from
$\epsilon_3+K\epsilon_1=-\epsilon_2$.
The dual follows by (2.30) with $\beta=\epsilon_3\ne0$ and
$M_{ij}=-E_{ji}-(\epsilon_1/\beta)\delta_{ij}$. In particular
its trace is still $\epsilon_2/\beta$.

Now let $M_{ij}=z_i\partial_{z_j}$, with commuting variables
for $\sigma=1$ and anticommuting variables and left derivatives
for $\sigma=-1$. Restrict to degree $d'$ for the Euler operator.
Commuting variables include the homogeneous Laurent quotients
in [the highest-weight proof](highest.md). The fermionic choice
is the exterior power of degree $d'$. Use
$$
 \beta=\sigma\epsilon_1,\qquad \epsilon_2=\sigma d'\epsilon_1.
$$
The signed Leibniz rule gives
$$
 \begin{aligned}
 M_{il}M_{kj}&=\delta_{lk}M_{ij}+
          \sigma(M_{ij}M_{kl}-\delta_{jk}M_{il}),\\
 (M^2)_{il}&=(K+\sigma(d'-1))M_{il},\\
 C_{\mathfrak{gl}}&=d'(K+\sigma(d'-1)).
 \end{aligned}
$$
The right side of (1) reduces to
$\beta(M_{ij}M_{kl}-[M_{ij},M_{kl}]/2)$.
The right side of (2) divided by $\epsilon_1^2$ is
$$
 1+\sigma d'(K+\sigma d')
  -\sigma d'(K+\sigma(d'-1))-d'=1 .
$$
This proves every relation, including the cubic scalar relation
sensitive to both the loop correction and the trace charge.

## The double root

For $K=2$ the defining and dual traceless actions are conjugate
by the invariant alternating form. Take
$$
 M(X)=\pi X+\frac{\epsilon_2}{2\beta}\operatorname{tr}(X)1 .
$$
In this formula $\pi$ projects onto the traceless part. At
$\beta=\epsilon_2$ this is the defining action. At
$\beta=\epsilon_3$ it is the conjugated dual, since
$\epsilon_2=-2\epsilon_1-\epsilon_3$.
Before specializing $\epsilon_2$, clear powers of $\beta$ in
(1) and (2). Every entry vanishes on each of the two distinct
linear divisors $\beta-\epsilon_2$ and $\beta-\epsilon_3$.
Their product divides the entries. Hence the relations hold
when that product is zero, even scheme-theoretically.

At $\epsilon_2=\epsilon_3=-\epsilon_1$ let
$H=\mathbb C[u]\otimes\mathbb C[s]/(s^2)$ and take
$$
 q=u,\qquad p=(-\epsilon_1+s)\partial_u,\qquad
 \beta=-\epsilon_1+s.
$$
The submodule $sH$ and quotient $H/sH$ have the same scalar
commutator. The extension does not split since
$\beta+\epsilon_1$ acts nontrivially on $H$ and vanishes on
both factors. The scalar zero mode $e/\beta$ detects the same
extension, since $e^2=-\epsilon_1^2\ne0$.

[Direct matrix and jet checks](modules.py) · [output](modules.log).
