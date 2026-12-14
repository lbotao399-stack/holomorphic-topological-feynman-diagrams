# Sharp local jet order for recovering the fan contacts

How much information must a local color-singlet field retain
before passing to bulk coordinates? The [single character](character-contact.md)
alone already loses a one-loop response. We enlarge the allowed
data to **every pointwise color-invariant polynomial** in the
full D3 superfield and its tangent jets through order $r$.
All components are allowed, including the constant ghost.
After forming each invariant one can take arbitrarily many
Taylor coefficients of the resulting field, at no cost to $r$.
Products of any such data are allowed. This is a much larger
test family than the [independent ordered characters](ordered-character.md)
at common position. We ask for the smallest $r$ determining
every cochain response at a fixed order. All ranks below refer
to matrix colors, with the same answer on the traceless sector.

**Theorem.** Take $n\ge1$, $D\ge0$, and nonzero gauge coupling
$g$. For $N\ge3$ the least local order recovering $Q_n$ on
ordinary products of single gravitons of total input tangent
order at most $D$ is
$$
 \boxed{\displaystyle r=\max\left(
            \left\lceil\frac{D+n}{2}\right\rceil,\,
            \left\lceil\frac{D+2n}{3}\right\rceil\right).}       \tag{1}
$$
The same result holds for **all** color-invariant input cochains
at this rank and grading. The upper bound works on polynomial
cochains at every rank. The [two-color calculation](../../../../notes/reviews/2026-12-13-contact-local.md)
gives the sharper $\lceil(D+n)/2\rceil$ for graviton products
at $N=2$. At $N=1$ the variations vanish. Here a differentiated
input letter contributes its entire tangent order, including
any derivative in the generating form $dC$.

In particular, even for a single fixed $n$ no finite jet order
works for every input at any interacting rank. This conclusion
allows arbitrary numbers of invariant fields and all their
subsequent derivatives. It applies to determining the actual
cochain values over supercommutative coefficients. It does not
exclude an operation accessing independent color data before
forming the invariants, or an equivalence on cohomology alone.

## Upper bound by moving tangent derivatives

Use the [full fan formula](../../../../sources/LLC_main.tex#L3972).
In an expanded term attach two-component formal momenta $p,q$
to the two endpoint letters and $l_1,\ldots,l_s$ to the surviving
input letters. Each momentum marks the tangent derivatives on
that letter, before multiplying. Write
$$
   L=\sum_i l_i,\qquad T=p+q+L,\qquad [p,q]=p_1q_2-p_2q_1.
$$
The total momentum $T$ is an ordinary derivative of the whole
contraction by the product rule. We may carry factors of $T$
outside and ignore them in the local order count. The remaining
monomials are $[p,q]^n$ times at most $D$ individual momentum
factors. Indeed the displaced input jets distribute their
derivatives onto the two endpoints and all spectator derivatives
keep their original orders. The color contractions are invariant:
one may first polarize the input into invariant coefficient
tensors, and each vertex and pairing is invariant. The transfer
of derivatives below changes no color tensor.

First distribute just the extra $\le D$ factors so no letter
carries more than $r$ of them. If one letter carries more,
replace enough of its momentum factors by $T$ minus the sum
of the other momenta. Since $D\le2r$, the other letters
together can receive all the excess. In each resulting monomial
write $d_1,d_2$ for the two endpoint loads and $d_3$ for
the maximum load on any one spectator, zero if absent.
Thus $d_i\le r$ and $\sum d_i\le D$.

Each spin bracket may place its two factors on any two of the
three groups $p,q,L$, up to a term using $T$ instead of one
of the factors. In fact
$$
                 [p,q]=[q,L]-[q,T]=[L,p]-[T,p].
$$
The three capacities for $n$ such brackets are
$c_i=\min(n,r-d_i)$. Their sum is at least $2n$. If none
is cut down to $n$ this uses $3r-D\ge2n$. With just one
cut down it uses $2r-D\ge n$, and with two it is immediate.
Choose integers $0\le e_i\le c_i$ summing to $2n$. Assign
$n-e_i$ brackets to the pair opposite $i$. These numbers sum
to $n$ and give group loads $e_i$. Expanding $L$ cannot put
more than $e_3$ factors on any single spectator. Every local
load is therefore at most $r$. The terms using $T$ have only
smaller local loads. This proves the upper bound constructively,
including for repeated odd letters by specialization.

## A three-color family invisible below the bound

Write $x,y$ for coordinates dual to the physical dotted derivatives,
$a=n+D$ and $b=n$. Form the supercommutative polynomials
$$
      R(x)=\prod_{j=1}^{a}(\alpha_j+x\beta_j),\qquad
      S(y)=\prod_{j=1}^{b}(\rho_j+y\sigma_j).
$$
All named coefficients are distinct odd generators in the
displayed order. Use matrix units $E_{ij}$ in three colors and
put
$$
 \begin{aligned}
 A&=\operatorname{diag}(-2,1,1),\\
 \gamma^1&=A,\qquad \gamma^2=\lambda R(x)S(y)E_{23},\\
 c&=\mu R(x)E_{12}+\nu S(y)E_{31}.
 \end{aligned}                                                 \tag{2}
$$
Each of $\lambda,\mu,\nu$ is one when its accompanying product
already has the prescribed parity and otherwise a fresh odd
constant. Scalars are even, the ghost odd. All other fields
are zero. Extend by zero in larger ranks. Define the exterior
orientation $\Omega$ as the coefficient of $P^a Q^b$ in
$$
       \lambda R(0)S(0)\,\mu R(P)\,\nu S(Q).
$$
It is a nonzero signed exterior monomial. The whole expression
equals $\Omega P^a Q^b$ since every affine factor at zero
kills its own constant term at the second point.

For any local order $k<r$, all invariant data on (2) are the
same as with only $A$ present. Indeed diagonal color conjugation
forces any nonconstant term in the three off-diagonal arrows
to use them equally often. Consider just one of each, with
orders at most $k$, at a common point. For a nonzero exterior
product every repeated affine factor must be differentiated
on at least one occurrence. The $a$ shared factors between the
$12$ and $23$ entries require $2k\ge a$. The full set shared
among the three entries requires $3k\ge a+b$. At least one
inequality fails. These are identities in the common tangent
point, so no subsequent derivatives of the invariant fields
restore a difference. This argument applies even when the
entries contain nilpotent coefficients in the scalars, as
required for identities of polynomial superfields.

## The graviton pair and its higher-order extension

At $n=1$ use the ordered inputs
$$
      \operatorname{Tr}(\gamma^1\gamma^2),\qquad
      \operatorname{Tr}(\beta_1\gamma^1-\beta_3\gamma^3).
$$
For $n\ge2$ take in order
$$
 \operatorname{Tr}(\beta_1\gamma^2),\qquad
 \operatorname{Tr}(\beta_2\gamma^1),\qquad
 \operatorname{Tr}(\beta_3\gamma^1),
 \qquad n-2\text{ copies of }
 \operatorname{Tr}(b'\gamma^1+\beta_3\beta_2),\quad b'=b/(\mathrm i g).
$$
These are length-two components of the single character by the
[ordered extraction](ordered-character.md#exact-response-on-ordinary-products)
and permutations of the odd directions. Place the first at the
origin and all others at $(t,0)$, and write $O(t)$ for the
ordinary product of their formal Taylor series. Then
$[t^D]O(t)$ has total input tangent degree $D$.

With $\tau=1/2$, the value on (2) is exactly
$$
  \boxed{\displaystyle
   Q_n([t^D]O(t))=
     (-1)^{n+1}g^2
     \left(\frac{3\tau}{32\pi^2}\right)^n
     \binom{n+D-1}{D}\Omega .}                                 \tag{3}
$$
The answer is zero on the configuration with only $A$. This
proves necessity of (1), even against arbitrary processing of
the lower-order invariant data.

To prove (3), let $m=n+1$. A common odd coordinate forces at
most one hit per graviton, hence exactly one per factor. In
the first pair the scalar hit must be on $\gamma^1$ to match
$\beta_1$. In the longer product all the partners and top
letters must be hit, since they vanish on (2). The alternatives
in each top trace contain two vanishing partners. Thus in both
cases the first factor leaves $\gamma^2(0)$ and every other
factor leaves $A$. The common odd factor is
$(-1)^m\theta_1\theta_2\theta_3$, selecting two ghost endpoints.
In the orientation with the $12$ ghost at the first endpoint
and the $31$ ghost at the last, the spin contraction takes
$n$ pure $x$ derivatives at the first and $n$ pure $y$
derivatives at the last. All mixed derivatives vanish.

The commutator trace has value $3^n$ for every placement of
the single $23$ spectator. In fact
$$
 [E_{23},E_{31}]=E_{21},\qquad
 [A,E_{31}]=3E_{31},\qquad [A,E_{21}]=3E_{21},\qquad
 \operatorname{Tr}(E_{12}E_{21})=1 .
$$
Reversing the two endpoints and the path gives the same value
including signs. The $m$ skew adjoint actions compensate the
sign $(-1)^m$ from spin and odd ghost exchange. As in the
[color normalization](ordered-character.md#common-odd-coordinates-and-color-order)
the two orientations therefore have combined factor
$(-1)^{n+1}g^2\tau^n/(32\pi^2)^n$, before the color trace
and the displacement integral.

Let $l_j$ be the first endpoint's barycentric weight of the
$j$th path input. When the first graviton occurs at position
$j$, the $x$ coordinate of that endpoint is $P=(1-l_j)t$.
The last endpoint's $y$ coordinate is zero. The ordered
exterior factor is thus
$$
   \Omega\left.\partial_P^n\partial_Q^n(P^{D+n}Q^n)\right|_{P=(1-l_j)t,\ Q=0}
       =\Omega\,\frac{(D+n)!}{D!}\,n!\,(1-l_j)^D t^D .
$$
There are $n!$ assignments for each $j$ and the fan mass is
$1/((n+1)(n!)^3)$. The moment formula below now gives
$$
       \frac{(D+n)!(n!)^2}{D!(n+1)(n!)^3}
       \frac{n(n+1)}{D+n}=\binom{n+D-1}{D},
$$
as asserted.

## The fan endpoint moments

Use expectation for the [fan measure](../../../../sources/LLC_main.tex#L3972)
divided by its mass, and write $r_j'$ for the weight of
input $j$ at the **last** endpoint. Let
$(u)_k=u(u+1)\cdots(u+k-1)$, with $(u)_0=1$.
For every $1\le j\le n+1$ and $k\ge0$ we have
$$
   \mathbb E[(r_j')^k]
        =\mathbb E[l_{n+2-j}^k]
        =\frac{(j)_k(2)_k}{(n+1)_k(n+2)_k}.                    \tag{4}
$$
The equality of left and right moments follows by reversing
the path with all its independent edge labels. The positive
projective fan domain and mass are preserved by this relabeling,
as are the endpoint weights with the two endpoints exchanged.
For a direct calculation take $b_i=r_{2i}$ in the
[translation formula](../../../../sources/LLC_main.tex#L2612).
For $i<n$ they are independent with normalized densities
$i(i+1)b_i(1-b_i)^{i-1}$. The last one is independent of those
and has density $n(n+1)b_n^{n-1}(1-b_n)$ after integrating
the last odd parameter. Thus $r_{n+1}'=1-b_n$ has the stated
moments. For $j\le n$, with $b_0=1$,
$$
                 r_j'=b_n b_{j-1}\prod_{i=j}^{n-1}(1-b_i).
$$
The moments multiply to
$$
         \frac{(n)_k}{(n+2)_k}\,
         \frac{(2)_k}{(j+1)_k}\,
         \prod_{i=j}^{n-1}\frac{(i)_k}{(i+2)_k},
$$
which telescopes to (4). Summing (4) and using
$\sum_{j=1}^{n+1}(j)_k=(n+1)_{k+1}/(k+1)$ gives
$$
 \frac{1}{n+1}\sum_{j=1}^{n+1}\mathbb E[l_j^k]
          =\frac{k!}{(n+1)_k}
          =\int_0^1 t^k n(1-t)^{n-1}\,dt .
$$
In particular $\sum_j\mathbb E[(1-l_j)^D]=n(n+1)/(n+D)$.
Only one-coordinate moments were used. This does not require
a joint uniform distribution of the endpoint weights.

## Checks

The [program](jet-threshold.py) checks 458,367 capacity
allocations through $n,D=24$, minimizes the largest necessary
exterior derivative load on the three arrows, and checks 648
oriented color placements. It independently integrates the
first endpoint by conditional moments of the odd and even
parameters. All 8,100 individual moments agree with the reversed
last endpoint. In orders one and two it also substitutes
the actual polynomial endpoint shifts for every permutation
and integrates by rational interpolation through $D=7$.

Reproduce the [record](jet-threshold.json) with

~~~sh
python3 -B jet-threshold.py | cmp - jet-threshold.json
~~~
