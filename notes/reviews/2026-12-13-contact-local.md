# Sharp local jet thresholds at two colors

Use the [local data convention](../../explore/twisted-holography-N4/annular-handle/unmarked/jet-threshold.md).
All color-invariant polynomials in the letters through tangent
jet order $r$ are available at a common point, together with
arbitrary subsequent Taylor derivatives of **whole** such
polynomials. The charge is the [ordered fan](../../sources/LLC_main.tex#L3972)
at $g\ne0$. Let $n\ge1$ be the loop order and $D\ge0$ the
maximum total input tangent order, including derivatives inside
each letter. Define the integers
$$
     r_2=\left\lceil\frac{D+n}{2}\right\rceil,\qquad
     r_3=\left\lceil\frac{D+2n}{3}\right\rceil .
$$

At $N=2$ the exact least $r$ determining all these $Q_n$ is

| Input at two colors | Minimum local jet order |
|---|---|
| Ordinary products of single gravitons | $r_2$ |
| All color-invariant cochains, odd $n$ and $D=0$ | $r_2$ |
| All other color-invariant cochain tests, allowing total order through $D$ | $\max(r_2,r_3)$ |

In the last two rows the input is unrestricted apart from color
invariance and the tangent bound. In particular we impose no
closure condition on it. The two rows distinguish the **families**
of allowed inputs, without a claim that each member requires the
full threshold. The lower bounds hold on actual configurations
over exterior algebras. They also work after removing the free
center. These results concern cochains prior to taking cohomology.

## Derivative rules

For the two endpoint letters use commuting momentum variables
$u,v$ with two tangent coordinates each. Their fixed derivatives
in the fan give $[u,v]^n$ with $[u,v]=u_1v_2-u_2v_1$. All
other derivatives together cost at most $D$, since the
displacement rule preserves total degree. We call these other
derivatives ordinary derivatives here, and keep the $n$ brackets
unexpanded. A momentum summed over a whole invariant factor
acts by an available total derivative of that factor.

A product of letters with a fixed invariant contraction, carrying
at most $2r$ ordinary derivatives and no brackets, can be read
through $r$. If one letter exceeds $r$, replace each excess
derivative on it by a total derivative minus the sum on all the
others. Even if the entire excess transfers to another single
letter, its resulting order is at most $r$. The same manipulation
applies to ordinary derivatives with brackets left intact, to
bound their individual counts by $r$ before distributing the
brackets.

For comparison the upper bound $\max(r_2,r_3)$ needs no
two-color assumption. Take that $r$ and let $d_1,d_2$ be the
ordinary orders on the endpoints and $d_3$ the largest
ordinary order on any spectator, zero if absent. Each is at most
$r$ after the preceding reduction. The three capacities
$\min(n,r-d_i)$ sum to at least $2n$. With no truncation this
uses $3r-D\ge2n$, with one truncation $2r-D\ge n$, and with
at least two truncations it is immediate. Choose integers $b_i$
within those capacities summing to $2n$. Write $s$ for the
sum of spectator momenta and $p=u+v+s$. Use $n-b_3$ copies
of $[u,v]$, $n-b_2$ copies rewritten $[u,p]-[u,s]$, and
$n-b_1$ copies rewritten $[p,v]-[s,v]$. This distributes
at most $b_i$ derivatives to each corresponding group, with
$p$ acting externally. The stated orders suffice.

## The two-color improvement

Use $r=r_2$. Separate the center. In traceless Pauli coordinates
every invariant color contraction is a sum of products of dot
products with at most one scalar triple product. This follows
by trace generation of matrix invariants and the Pauli
multiplication law, reducing any two alternating tensors by
the determinant of Kronecker deltas. Equivalently one can
polarize to multilinear matrix invariants, whose permutation
contractions are products of traces, before restoring odd
coefficients in their fixed order. We permute only the color
indices in identities below.

If the endpoints lie in distinct factors, each factor costs at
most $D+n\le2r$ after expanding brackets. If both are in the
same dot product, replace every $[u,v]$ by $[u,u+v]$ so that
only $n$ derivatives are internal to that pair. These terms
are all available. The remaining case is an alternating triple
containing both endpoints. For odd $n$ and $D=0$ the two
endpoint superfields give a symmetric tensor in their colors,
since the spin sign cancels the exchange of odd fields. Thus
this last case vanishes on unrestricted inputs at those orders.

For products of single gravitons, at least $n+1$ traceless
spectator letters are present in every nonzero term. Indeed
[single-factor double hits vanish](../../explore/twisted-holography-N4/annular-handle/unmarked/ordered-character.md#why-this-many-slots-suffice),
and every hit factor needs a remaining traceless letter, since
a central matrix in the adjoint chain gives zero. At $n=1$ the
general bound already equals $r_2$. For $n\ge2$ an endpoint
triple therefore always has a spare dot product.

Write such a term as $(U,V,S)(X\cdot Y)$ in Pauli coordinates,
where $U,V$ are the endpoints and the parentheses indicate the
scalar triple product. Use $u,v,s$ for their three momenta in
this paragraph and $d_U,d_V,d_S,d_X,d_Y$ for the five ordinary
orders. Put
$$
   a=\max(0,n+d_U-r),\qquad b=\max(0,n+d_V-r).
$$
Then $a+b\le n$ since $D+n\le2r$. Replace $a$ brackets by
$[u+v+s,v]-[s,v]$ and $b$ by $[u,u+v+s]-[u,s]$.
Suppose $l$ copies of $[s,v]$ and $k$ copies of $[u,s]$
remain. Each of the $h=a+b-l-k$ derivatives on the whole
triple is written as an external derivative on the five-letter
product minus a derivative on $X\cdot Y$. Let $x,y$ be the
new orders on $X,Y$, so $x+y\le d_X+d_Y+h$. Both endpoints
are within $r$. The order on $S$ is $d_S+l+k$.

If $d_S+l+k\le r$, the triple is available and the other pair
has total at most $2r$. Otherwise set $j=d_S+l+k-r>0$.
We have
$$
       j\le l,\qquad j\le k,\qquad x+y+j\le r .
$$
Indeed $d_S+k\le d_S+b\le r$ and likewise for $l$, while
$d_S+l+k+x+y\le D+n\le2r$. Now use the exact three-dimensional
identity
$$
  (U,V,S)(X\cdot Y)
   =(U,V,X)(S\cdot Y)+(X,V,S)(U\cdot Y)+(U,X,S)(V\cdot Y).
$$
The first summand works since the new pair has total at most
$2r$. In the second, transfer $j$ of the $l$ brackets $[s,v]$
by replacing $s$ with the momentum of the **new** triple
minus the momenta of $X,V$. This moves $j$ derivatives from
$S$ to $X$ or to the whole triple without increasing the
order on $V$. The bound $x+j\le r$ suffices. Use $j$ of the
$k$ brackets $[u,s]$ in the third summand in the same way.
This proves the improvement for all products of single gravitons.

## A lower bound with only single gravitons

Take $L=n+D$. Form two even polynomial profiles $A,B$ by using
the same product of $L$ independent odd affine forms in the
argument. If $L$ is odd multiply each by its own private odd
generator. For a fixed nonzero exterior monomial $\Omega$ with
the appropriate ordering,
$$
                       A(x)B(t)=(t-x)^L\Omega.
$$
This follows from
$(\alpha+x\beta)(\alpha+t\beta)=(t-x)\alpha\beta$.
Any product of two jets from these profiles at a common point
vanishes if their total order is less than $L$, including two
jets from the same profile.

Using Pauli matrices divided by two as $t_i$, set
$$
 \gamma^1=t_3,\qquad \gamma^2=t_1 B(x),\qquad
 c=\xi A(x)T+\eta\,y^n t_3/n!,\qquad
 T=\begin{cases}t_1&n\text{ odd},\\ t_2&n\text{ even}.\end{cases}
$$
Here $\xi,\eta$ are new independent odd constants. All omitted
components vanish. If $2r<L$, every local invariant through $r$
agrees with deleting both profiles. Two occurrences vanish by
the order bound, and one changes sign under conjugation by the
third Pauli matrix. Equality holds identically as functions,
so all total derivatives agree.

Use the [inputs and normalization](2026-12-13-contact-rank.md#normalization-and-inputs)
with one marked factor. At $n=1$ replace $J_1$ by
$\operatorname{Tr}(\beta_1\gamma^2)$. At $n\ge2$ replace $J_3$
by $\operatorname{Tr}(\beta_3\gamma^2)$. Only that factor
is displaced in $x$ by $t$. In $J_1$ the alternative partner
$\beta_2$ cannot contribute alongside the $\beta_2$ in $J_2$
because the common odd variable would repeat. The marked slot
leaves $t_1 B(t)$ and every other slot leaves $t_3$.

Write $p_j$ for the weight of path position $j$ in the first
endpoint and $m=n+1$. The marked slot must be last in path
order because an innermost adjoint action of $t_3$ on the
second endpoint $t_3$ gives zero. There are $n!$ remaining
assignments. The color trace
$\operatorname{Tr}(T\,\operatorname{ad}_{t_3}^n[t_1,t_3])$
is $-\tau$ for odd $n$ and $-\mathrm i\tau$ for even $n$,
with $\tau=1/2$. The profile contribution is
$$
 A^{(n)}(p_m t)B(t)=
            (-1)^n\frac{L!}{D!}(1-p_m)^D t^D\Omega .
$$
Thus the coefficient of $t^D$ in units of
$g^2\tau^n\xi\eta\Omega/(32\pi^2)^n$ is
$$
  \frac{\tau L!}{D!\,n!\,(n+1)!}\,
       \mathbb E(1-p_m)^D
    \begin{cases}1&n\text{ odd},\\ \mathrm i&n\text{ even}.\end{cases}
$$
The expectation in the normalized fan is strictly positive.
The [endpoint moments](../../explore/twisted-holography-N4/annular-handle/unmarked/jet-threshold.md#the-fan-endpoint-moments)
also follow here by multiplying the independent odd-index
parameter moments for $p_m$. With $(a)_j=a(a+1)\cdots(a+j-1)$,
including $(a)_0=1$, we obtain
$\mathbb E p_m^j=j!(2)_j/((n+1)_j(n+2)_j)$.
This proves the lower bound $r_2$ at every order.

## Sharpness for unrestricted cochains

It remains to force $r_3$ for even $n$ and for odd $n\ge3$
with $D\ge1$. At $n=1$ we already have $r_3\le r_2$.
Use two independent pairs of profiles as above with
$$
       A(x)B(t)=(t-x)^{n+D}\Omega_x,\qquad
       H(y)J(s)=(s-y)^n\Omega_y .
$$
With a further even square-zero factor $e$ from a private odd
pair, take
$$
       c=\xi A(x)t_1+\eta H(y)t_2,\qquad
       \gamma^1=e\, B(x)J(y)t_3
$$
and all else zero. Repeating any one of the three labels costs
a square of $\xi,\eta$ or $e$. The only nonconstant invariant
that can survive uses all three since the colors are mutually
orthogonal and traceless. At a common point this needs $n+D$
derivatives in $x$ and $n$ in $y$, impossible if $3r<D+2n$.
Again equality with the zero configuration holds for all
subsequent total derivatives.

Use component dot products in the orthonormal color coordinates
$\operatorname{Tr}(t_i t_j)/\tau=\delta_{ij}$. In the next
formulas remove $g^2\xi\eta e\Omega_x\Omega_y/(32\pi^2)^n$.
At even $n$ take the input
$$
 (\beta_1\cdot\beta_2)(\beta_3\cdot\partial_x^D\gamma^1)
                   (b'\cdot b')^{n/2-1}.
$$
At odd $n\ge3$ take
$$
  \epsilon_{ABF}(\partial_x^D\beta_1)^A
     \beta_2^B(\gamma^1)^F(\beta_3\cdot b')
                    (b'\cdot b')^{(n-3)/2},
$$
summing color indices with $\epsilon_{123}=1$.
Every partner and top component must be hit. The angular
product of the profile derivatives is $(n+D)!n!$ in the
even case. In the odd case there is also $(-1)^D p_i^D$
when the first partner occupies position $i$. Its entire input
order has to transfer to the first endpoint since the second is
independent of $x$. The fan and the $m!$ assignments contribute
$(-1)^{n+1}/(n!)^2$ times the average ordered color matrix entry
$12$, as in (1) of the [rank proof](2026-12-13-contact-rank.md).
Here each component derivative has no trace multiplier.
With the color calculation below the answers are exactly
$$
 \begin{cases}
  \displaystyle
  \mathrm i\,\frac{n+3}{3}\,\frac{(n+D)!}{n!}, & n\text{ even},\\[4pt]
  \displaystyle
  (-1)^D\frac{(n+D)!}{n!}\frac{m+1}{3m}
             \left(\mathbb E p_1^D-\mathbb E p_m^D\right),
                         & n\text{ odd},\ D\ge1 .
 \end{cases}
$$
Here $\mathbb E p_1^D=(2)_D/(n+2)_D$ by path reversal.
The ratio to $\mathbb E p_m^D$ is $(n+1)_D/D!>1$.
This proves the additional lower bound.

### Ordered color averages

Write $M_a=\operatorname{ad}_{t_a}$ in the traceless basis
and $Z=\sum z_a M_a$ for three independent standard real
Gaussian coordinates. This use of Gaussian moments is just
the sum over Kronecker pairings. We have
$Z^2=|z|^2 I-zz^{\mathsf T}$ and
$\mathbb E |z|^{2k}=(2k+1)!!$ by the three elementary
one-dimensional moment recursions. The double factorial is
the product down to one in steps of two.

At even $n$, averaging the placements of the one color $F$
and the contracted pairs gives
$$
 \frac{\mathbb E\,\partial_{z_F}Z^m}{m(m-2)!!}
   =\frac{\mathbb E\,z_F Z^m}{m!!}
   =\frac{m+2}{3}M_F.
$$
Indeed $m$ is odd and $Z^m=|z|^{m-1}Z$. For $F=3$ the $12$
entry of $M_F$ is $-\mathrm i$.

At odd $n$, fix the position $i$ of color $A$. Averaging the
position of $B$ and the remaining pairs gives
$$
  \frac{\sum_{a,b}\epsilon_{abF}\,
       \mathbb E\,\partial_{z_b}(Z^{i-1}M_a Z^{m-i})}
       {(m-1)!!}
   =\frac{\mathbb E\left(
        Z^i M_F Z^{m-i}- Z^{i-1}M_F Z^{m-i+1}\right)}
        {\mathrm i (m-1)!!}.
$$
Gaussian integration by parts inserts $z_b$, and the color
identity is $\sum_{a,b}\epsilon_{abF} z_b M_a=[Z,M_F]/\mathrm i$.
For $0<j<m$ the matrix $Z^j M_F Z^{m-j}$ equals
$|z|^{m-2}z_F Z$. This follows by multiplying the two identities
$Z M_F Z=z_F Z$ and $Z^3=|z|^2 Z$, using the first alone at
$j=m-j=1$. Its mean is $(m+1)!! M_F/3$. For $j=0,m$ the mean
is twice this by the expression for $Z^2$. Thus the $12$ entry
at $F=3$ vanishes at every interior position and equals
$(m+1)/3$ at the first and its negative at the last. This is
the endpoint difference used above.

## Exact checks

The [script](2026-12-13-contact-local.py) checks 7,250,058
distributions of derivative orders, including 67,712 requiring
a triple exchange. It computes both extreme endpoint moments
by backward integration through order 16 and degree 25. It
also sums the Pauli color assignments and all input permutations
directly through order eight, recovering the two alternating
families of averages independently of the Gaussian argument.

~~~sh
python3 -B 2026-12-13-contact-local.py | cmp - 2026-12-13-contact-local.json
~~~
