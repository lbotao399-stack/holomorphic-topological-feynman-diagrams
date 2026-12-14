# Classical variation of the higher fan contacts

Take the [bounded tangent spin comparison](field-spin.md) with
$N\ge2$, $g\ne0$, and absolute tangent rotation weights at most $w$.
An assignment may contain arbitrarily many fields with these weights.
It is assumed to be color invariant, tangent translation and rotation
covariant, and natural under linear substitutions of the odd
constants. We require it on all polynomial D3 superfield profiles
over finite exterior algebras. The subsequent computation may use
the entire assigned fields and the input labels but no other
D3-dependent data.

**Theorem.** For every $n\ge2$ and $D>w$, such a computation
cannot return $Q_n$ on all ordinary products of single gravitons
of total tangent order $D$, even allowing an arbitrary $Q_0$-closed
error. This includes all $Q_0$-boundaries. With the usual full
polyvector and Dolbeault fields $w=2$ suffices. The first witness
here uses three length-two gravitons, $n=2$ and $D=3$.

The test concerns the differential of the output. In particular,
one may redefine the input by a quantum cochain $Z$ as long as
$QZ$ vanishes through order $n-1$. Indeed, writing
$Q=\sum_{j\ge0}\hbar^j Q_j$ and reading $Q^2Z=0$ at order $n$
gives $Q_0[\hbar^n]QZ=0$ in this case. At $n=2$ this includes
$Q_0Z_2+Q_1 Z_1$ for any $Q_0$-closed $Z_1$.
The result leaves open comparisons that also change the lower
coefficients, allow independent several-point fields, or only
identify the cohomology of the full quantum differential.
At $n=1$ the first variation of the fan on a classical cycle
is itself $Q_0$-closed by the order-one differential identity.

## The profiles and the missing weight

Put $L=n+D-2$. Use $L+2$ independent odd affine forms
$R_i(x)=\alpha_i+x\beta_i$, indexed by $i=1,\ldots,L,H,F$,
with all $2(L+2)$ coefficients independent odd generators. Set
$$
 \begin{aligned}
   A(x)&=a R_H(x)\prod_{i=1}^L R_i(x),&
   B(x)&=b R_F(x)\prod_{i=1}^L R_i(x),\\
   H(x)&=h R_H(x),& F(x)&=f R_F(x).
 \end{aligned}
$$
Here $a,b$ are products of one private odd generator each for
even $L$ and two each for odd $L$. The two additional generators
$h,f$ are private and odd. The four profiles are even.
Define the nonzero signed exterior monomial $\Omega$ by
$$
       A(P)B(t)H(Q)F(U)
        =(t-P)^L(Q-P)(t-U)\Omega .                               \tag{1}
$$
Each pair of identical affine forms at two arguments contributes
their difference times $\alpha_i\beta_i$ in the chosen order.
In particular $A(P)H(P)=0$ identically.

Use the Pauli matrices divided by two in one color block, so
$\operatorname{Tr}(t_i t_j)=\tau\delta_{ij}$ with $\tau=1/2$.
With three further independent odd constants take
$$
 \begin{aligned}
  T&=\begin{cases} t_2 & n\text{ odd},\\ t_1 & n\text{ even},\end{cases}\\
  \gamma^1&=t_3,\qquad \gamma^2=t_1 B(x),\\
  c&=\xi A(x)T+
       \left(\frac{\eta y^{n-1}}{(n-1)!} H(x)+\chi y F(x)\right)t_3 .
 \end{aligned}                                                   \tag{2}
$$
All omitted coefficients vanish. Write $C$ for this superfield
and $C_*$ for its value with $A=B=0$, keeping both diagonal ghosts.

The assigned fields agree on $C$ and $C_*$. They also agree on
$$
       C+\epsilon C^2,\qquad C_*+\epsilon C_*^2                  \tag{3}
$$
with a new odd constant $\epsilon$. Indeed, precomposing with
this shift preserves all the covariance conditions, using linear
substitutions fixing $\epsilon$. It suffices to prove the first
equality while allowing this extra weight-zero parameter.

At the tangent origin replace the coefficients $\eta y^{n-1}/(n-1)!$
and $\chi y$ by $\sum_{j=0}^{n-1} e_j y^j$ and $u_0+u_1y$ with
independent odd coefficients. Apply the
[exterior rescaling argument](field-spin.md#why-all-assigned-fields-agree).

* In a term distinguishing the two fields, both the entire
  $\xi a$ group and all of $b$ occur. Reciprocal rescalings
  within each group force the all-or-none condition, and the
  reflection by $\operatorname{diag}(\mathrm i,-\mathrm i)$
  forces simultaneous occurrence.
* One $e_j$ occurs precisely when $h$ occurs, by rescaling all
  $e_j$ together inversely to $h$. The same holds for one
  $u_k$ and $f$.
* For each shared affine form scale both its coefficients
  together. Compensate by inverse rescaling of one private
  generator in **each** incident profile. Thus both odd
  coefficients of each of the first $L$ forms must occur.
  The form $R_H$ contributes both coefficients if $h$ occurs
  and one otherwise. The same rule holds for $R_F$ and $f$.

Under $(x,y)\mapsto(sx,s^{-1}y)$ a full pair contributes weight
one and a single member contributes zero or one. An $e_j$ costs
at most $n-1$ and a $u_k$ costs at most one. The minimum weight
of a distinguishing term is therefore
$$
              L+\min(0,1-(n-1))+\min(0,1-1)=D.
$$
It exceeds every allowed weight. The constant part with respect
to the two off-diagonal private groups agrees by substitution.
Translation replaces the $\alpha_i$ by $\alpha_i+x_0\beta_i$
and effects linear substitutions on the $e_j,u_k$ via the
binomial formula. Thus the equality holds as entire fields.
The same polynomial translation argument as for the original
weight bound applies after smearing any distributional
coefficients in the normal variables.

## Evaluating the variation

Use the ordered ordinary product $O(t)$ of
$$
 \operatorname{Tr}(\beta_1\gamma^1-\beta_2\gamma^2),\qquad
 \operatorname{Tr}(\beta_2\gamma^1),\qquad
 \operatorname{Tr}(\beta_3\gamma^2),\qquad
 n-2\text{ copies of }
 \operatorname{Tr}(b'\gamma^1+\beta_3\beta_2),
 \qquad b'=b/(\mathrm i g).
$$
Here $b$ in $b'$ is the top D3 letter. Displace only the third
factor by $(t,0)$. The answer on (2) is
$$
 \boxed{\displaystyle
 Q_0Q_n([t^D]O(t))=
 \frac{g^3\tau^{n+1}\chi\xi\eta\Omega}{(32\pi^2)^n}
 \frac{n(n+D-1)!}{D!\,n!\,(n+1)!}\,
      \mathbb E(1-p)^D
 \begin{cases}
     1 & n\text{ odd},\\
     -\mathrm i & n\text{ even}.
 \end{cases}}                                                    \tag{4}
$$
Here $p$ is the coefficient of the last path input at the first
endpoint under the normalized fan measure. On $C_*$ the answer
is zero.

To derive (4), the [common odd-coordinate rule](ordered-character.md#common-odd-coordinates-and-color-order)
forces one hit on each input. The first three hits each consume
at least one odd coordinate. They must be partner derivatives
with distinct indices, so the alternative $\beta_2$ in the
first factor is excluded. The remaining hits must be on $b'$.
This argument works **before** restriction to (2), so even on
(3) only the two ghost endpoints and scalar spectators occur.

The [classical action](../../../../sources/LLC_main.tex#L4774)
is $Q_0 C=C^2$. Substituting (3) and taking the coefficient
of $\epsilon$ from the left gives
$$
       \delta c=\mathrm i g c^2,\qquad
       \delta\gamma^i=\mathrm i g [c,\gamma^i] .
$$
In the second formula the sign uses $\epsilon\theta_i=-\theta_i\epsilon$.
A diagonal ghost cannot rotate a spectator at $y=0$. A variation
of a spectator by $\xi$ would require two differentiated diagonal
ghosts. The $\chi$ term has degree at most two, so it cannot
survive at $n>2$. At $n=2$ both diagonal ghosts have only the
mixed second derivative, so their contribution is the square of
the same odd constant and vanishes. This uses the fact that both
$H$ and $F$ are affine.

The diagonal terms commute in color, and the $\xi,\eta$ pair
vanishes identically by $A H=0$ before differentiation. The sole
variation of the ghost is
$$
             \delta c=\mathrm i g\chi\xi\,y F(x)A(x)[t_3,T].
$$
Put it at the first endpoint and let the second have the $\eta$
profile. Denote the two translated first tangent coordinates by
$P,Q$. The two second tangent coordinates are zero. Exactly one
of the $n$ spin contractions must differentiate the first endpoint
in $y$, giving coefficient $-n$. After the $(n-1)!$ cancellation
at the second endpoint, the scalar calculation including the
displaced spectator is
$$
 \begin{aligned}
 -n\partial_P^{n-1}\partial_Q
     \big(A(P)B(t)H(Q)F(P)\big)
   &=-n\partial_P^{n-1}\partial_Q
       \big((t-P)^{L+1}(Q-P)\big)\Omega\\
   &=(-1)^n\frac{n(n+D-1)!}{D!}(t-P)^D\Omega .
 \end{aligned}                                                    \tag{5}
$$
In color the displaced spectator must act innermost on $t_3$.
It follows that $P=pt$. The chain with the additional rotation is
$$
  \operatorname{Tr}\left([t_3,T]\operatorname{ad}_{t_3}^n[t_1,t_3]\right)
     =\begin{cases}\mathrm i\tau& n\text{ odd},\\
                     \tau& n\text{ even}.\end{cases}
$$
There are $n!$ orders of the other spectators. The two endpoint
orientations have equal integrals by reversing the path, since
the spin and ghost sign $(-1)^{n+1}$ cancels the sign of the
reversed adjoint chain. Including both orientations, the signed
factor is $(-1)^{n+1}g^2\tau^n/(32\pi^2)^n$ as in the
[ordered calculation](ordered-character.md#common-odd-coordinates-and-color-order).
Multiplying by $\mathrm i g\chi\xi\eta$, the color trace, (5),
$n!$ and the fan mass $1/((n!)^2(n+1)!)$ yields (4).

The [moments](jet-threshold.md#the-fan-endpoint-moments) are
$$
       \mathbb E p^k=\frac{k!(k+1)!\,n!(n+1)!}{(n+k)!(n+1+k)!}.
$$
The factor $\mathbb E(1-p)^D$ is positive since $0<p<1$ in the
interior. In particular at $n=2,D=3$ the coefficient of
$\chi\xi\eta\Omega$ is
$$
  -\frac{\mathrm i g^3\tau^3}{(32\pi^2)^2}
   \frac{2\cdot4!}{3!\,2!\,3!}
       \left(1-\frac36+\frac3{20}-\frac1{50}\right)
    =-\frac{21\mathrm i g^3\tau^3}{50(32\pi^2)^2}.
$$

Any proposed output depending only on the assigned fields agrees
on the two profiles (3). If its difference from $Q_n([t^D]O(t))$
is a $Q_0$-closed cochain, that difference has zero coefficient
of $\epsilon$ in the substitution (3). Hence the two values of
(4) would coincide. Their nonzero difference proves the theorem.

## Replay

The [exact calculation](classical-defect.py) expands the four
even profiles in (1) before varying the ghosts and all scalar
spectators. It uses the exterior order $\epsilon,\chi,\xi,\eta$,
all spin splittings, both orientations and each possible position
of the displaced factor. The other $n!$ orders have equal
weights. It compares the resulting coefficients with (4) for
$2\le n\le9$ and $0\le D\le8$, testing 9,342 color and orientation
terms and 2,160 possible exterior weight choices.

~~~sh
python3 -B classical-defect.py | cmp - classical-defect.json
~~~
