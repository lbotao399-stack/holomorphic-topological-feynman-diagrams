# Nine bare contacts with two one-layer arms

The [exact table](two.json) contains every original geometric
coefficient as a rational sum of convergent scalar periods. The
[detector](two_sign.json) of the nine graphs together is a **nonzero
polynomial in the gauge rank**. This conclusion survives the signed
colour sum. It does not require numerical recognition of any period.

## Reading a row

Take the original order of inputs, determinant convention and momentum
coordinates $c,d$ of the [single-arm calculation](single.md).
Use the nine edges in the order given by each record. For positive
resistances $T_i$ let $U$ be the sum of spanning-tree complements.
For a tuple of indices of sum 26 use the scale-free integral
$$
 I(\alpha)=
 \int_{T_0=1}\frac{\prod_{i=0}^8 T_i^{\alpha_i-1}}{U^{13/2}}
                \prod_{i=1}^8 dT_i .
$$
The first entry of each row is $2\alpha$. The next three arrays give
the three graph polynomials. For base index $j$ they are ordered
$j,j+1,j+2$. The six entries of each array multiply the monomials
$$
 c^2,\ c^2d,\ c^2d^2,\ c^3,\ c^3d,\ c^4,
$$
in that order. Sum the polynomials times $I(\alpha)$ and restore
$\pi^2[p_0,p_1]^6$. Equivalently replace $c^i d^j$ by
$[p_0,p_1]^{6-i-j}[p_3,p_2]^i[p_0,p_2]^j$ and keep the $\pi^2$.
This last form includes dependent pairs. The extension follows by
polynomiality and interpolation from finitely many full-rank inputs.

The last array is already specialized to the
[determining input](../quadratic/README.md) and summed over the
three graphs with their original symmetry divisors, all permutations,
alternating signs and colour tensors. It gives the four coefficients
at powers $0,2,4,6$ of the gauge rank. The common factor is
$\pi^2 I(\alpha)$ **before** restoring the heat factor and dividing
by 64. The [assembly](assembly.py) reproduces every entry both from
the ordered labels and after the signed exchanges.

## Reusing the two-marked-edge exterior product

The [classification](classification.md) gives the two oriented
networks on slots 0 and 1. Each is a single layer. On slot 0 use
$x,h,u$ for the parallel fraction, outgoing lead fraction and
first-path share, and $m,n$ for the two downstream tail fractions.
Use $X,H,V,v,w$ on slot 1. The offsets on the two edges are
$$
 (z,y)=(x(m-n),h+xn),\qquad
 (r,s)=(Xc(v-w),-H+X(d(v-w)-w)).
$$
Let $e=C_0,f=C_1$ be the marked cycle rows in the notation of
[single.md](single.md), and let $I^x$ denote the four transverse
chord currents. There is no transverse tree flow. Consequently
$$
 G I^x=-T_0 z e^{\mathsf T}-T_1 r f^{\mathsf T}.
$$
Write $A=e\,d\log(T_0z)-eG^{-1}dG$,
$B=f\,d\log(T_1r)-fG^{-1}dG$, and $J=M_{01}/U$.
The differential of the last equation gives
$$
 T_0 z A+T_1 r B=-(d I^x)^{\mathsf T}G .
$$
Its right side is zero after wedging with the eight core current
differentials. The [local metric calculation](../k4/local.md)
gives the crossed-arm entry $J\,du\wedge dV$. The two mixed rows
are $du\wedge A$ and $dV\wedge B$. Extract the ordered share
differentials. The four-form is
$$
 J\operatorname{Pf}(\Omega)
 +\sum_{a,b,\ c'<d'}\epsilon_{abc'd'}\,
   A_a\wedge B_b\wedge\Omega_{c'd'} .
$$
The first two indices run over all ordered pairs. Substituting
$B=-T_0 z A/(T_1 r)$ gives exactly $-T_0 z/(T_1r)$ times the
single-arm form, since there $\Phi=-T_1 rJ/(T_0 z)$.
This calculation only needs the two-armed problem to have the same
particular flow from the first downstream vertex to the second.

Thus [the integer exterior calculation](single_base.py) applies
with the [new graph and flow](two.py). Write $F_{ijk}$ for its
collected time polynomials multiplying $z^i r^j(zs-yr)^k$.
They have $i+j+k=3$ and $j\ge1$ throughout. Each term therefore
cancels the apparent divisor $r$ separately. Relative to the
single-arm case the second offset Jacobian becomes $-c(v-w)$ and
the additional terminal determinant is $-c$. For each layer the
local positive factor after removing its metric square root is
$$
 \sqrt{T_0}\,x^{1/2}u^{3/2}(1-u)^{-1/2}
$$
or the same expression with $T_1,X,V$. A split layer multiplies
this by $-(1-u)/u$ or $-(1-V)/V$.

After removing these two local factors and $[p_0,p_1]^6$, the
density in the original labels is
$$
 -\sigma\frac{c^2(m-n)(v-w)T_0T_1}{8rU^{13/2}}
   \sum_{ijk} F_{ijk}z^i r^j(zs-yr)^k .
$$
The remaining overall sign $\sigma$ is constant on a labelled
chart, being a permutation of a fixed exterior product. The
[direct check](two.py) computes that sign from the full original
nineteen-edge density on two different facets, at three nonzero
rational points for every graph. It equals minus the product of
the length-chart sign and the cycle sign. For the former, order the
two directed leads and the two branches in each layer before the
seven ordinary edges. Each four-length substitution has negative
Jacobian so the two signs cancel. Tail subdivision has positive
Jacobian in path order. For the latter, select the two first-path
currents and four terminal chords, taking the entering current
on each marked chord. Both determinants are recorded separately.

| Indices | $\sigma$ | Monomials before moments | Raw powers | Surviving orbits |
|---|---:|---:|---:|---:|
| 59–61 | $1$ | 3,618 | 1,580 | 433 |
| 286–288 | $-1$ | 2,525 | 1,262 | 640 |
| 383–385 | $1$ | 3,142 | 1,499 | 405 |

Here a raw power refers to a distinct ordered scalar index tuple
for one common exterior product. The original time exponents of a
monomial in $F$ increase by $5/2$ in the first two slots and by
one on the others to give $\alpha$. All 510 proper nonempty subsets
pass the strict face inequalities before integration, with smallest
margin $1/2$ in every family.

## Both arm moments

After removing $\pi$ per arm the share factors are $3/8$ on an
unsplit layer and $-1/8$ on a split layer. To compute the remaining
moment of $z^p y^b$ include the extra $m-n$ from the preceding
density. For $0\le j\le b$ the expansion coefficient is $\binom bj$.
The integral of $x^{1/2+p+j} h^{b-j}$ on $x+h<1$ is
$$
 \frac{(b-j)!}{\prod_{\ell=0}^{b-j+1}(3/2+p+j+\ell)} .
$$
Writing $a=p+1$, the corresponding tail factor is
$$
 \frac{1}{a+j+2}
 \left(\frac{a!\,j!}{(a+j+1)!}
       +{\bf1}_{\rm split}\frac{(-1)^a}{a+1}\right).
$$
Use $n=mt$ on $n<m$ and $m=nt$ on the second triangle.
Let $L(p,b)$ be the resulting sum with the share included, and
$L'$ its counterpart with the second split flag. In the density
the $ijk$ term after both moments, apart from $-\sigma/8$, becomes
$$
 \sum_{\ell=0}^k\sum_{a=0}^\ell
 (-1)^{k-a}\binom k\ell\binom\ell a
 c^{j+1+k-\ell}d^a
 L(i+\ell,k-\ell)\,
 L'(j-1+k-\ell+a,\ell-a).
$$
This is the binomial expansion of $zs-yr$, followed by the one of
$s=-(H+Xw)+dX(v-w)$. Only nonnegative moment powers are needed.
For every scalar orbit the two split exchanges hold at all 24
assignments, including when a full graph vanishes on that assignment.

## A signed physical inequality

Denote the four last-column totals summed with $I(\alpha)$ **without**
the common $\pi^2$ by $D_0,D_2,D_4,D_6$. Then
$$
 \boxed{57D_0-576D_2+64512D_4-266240D_6
 <-\frac{2698734427}{412300114414104320409600}} .
$$

Here is a constructive way to obtain the weights. In each family
average each time monomial over the permutations of the terminal
graph preserving the two marked slots as a set. This preserves its
integral by change of variables. Remove the common factor
$(T_0T_1)^{1/2}$, and take the four polynomials modulo $M_{01}^2$,
where $M_{01}=e\operatorname{adj}(G)f^{\mathsf T}$. The respective
remainders are proportional to
$$
 (1,131/192,1/192,0),\quad
 (1,19/192,0,0),\quad
 (1,35/192,-3/128,-3/512).
$$
The primitive integer relation annihilating all three rows, with
positive third entry, is the one displayed. For the **negative** of
this combination the full numerators in each family are
$$
 \text{factor}\cdot(T_0T_1)^{5/2} M_{01}^2
  \cdot\text{positive polynomial}.
$$
The [exact polynomial division](two_sign.py) gives the complete
[polynomials and coefficients](two_sign.json). Their only coefficients
after removing the indicated factor are 263, 315 and 630.

| Base | Factor | Count of 263 | Count of 315 | Count of 630 | Transfer terms |
|---|---:|---:|---:|---:|---:|
| 59 | $16/175$ | 15 | 20 | 2 | 11 |
| 286 | $32/175$ | 16 | 24 | 8 | 7 |
| 383 | $1984/33075$ | 15 | 20 | 8 | 10 |

Thus no negative terms remain after factoring the square. On the
box $1\le T_i\le4/3$ with $T_0=1$, the three transfer polynomials
are at least $206/27,98/27,10$ respectively by direct monomial
bounds. The denominator is at most
$(81(4/3)^4)^{13/2}=16^{13}$. Multiplying the respective lower
bounds by the volume $3^{-8}$ gives the displayed result, strict
because the remaining domain has positive measure and the
polynomials are nonzero. In particular, at least one rank
coefficient is nonzero. The [integrated derivative argument](fixed/README.md) proves a strict negative sign at every real rank. Cancellation against other graphs remains possible.

The [rational series](two_series.md) evaluates each period with
a certified tail. The [angular integration](mixed.md) gives a second
representation with at most four real variables.

~~~sh
python -B two.py
python -B two_sign.py
~~~
