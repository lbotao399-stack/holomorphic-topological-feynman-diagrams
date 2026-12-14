# A fully integrated face of the sixth-order paired detector

Here is an exact contribution of fifteen monomials to the
**physical** coefficients of [periods.md](periods.md), including
the fourteen length integrals in addition to the four positions.
It enters two of the three open powers. In the units of (1)
there the answer for this face is
$$
 \boxed{\displaystyle
  (\Delta c_2,\Delta c_4,\Delta c_6)
      =\frac{(504,10,0)}{3840}
          \left(\frac{181758788384}{246386155640625}
                   -\frac{9718613}{130024440000}\pi^2\right).}       \tag{1}
$$
The first two entries are strictly positive by the integral below.
These are terms already included in [the full series](spectral.md).
Subtract the corresponding numerator terms if inserting (1)
separately. In particular the remaining part of graph 176 still
contributes to the calculation.

More generally on core 28 the method integrates **every convergent
monomial** with integer powers $a_i$ in log volume whenever
$$
        \max(a_6+a_7+a_{14},\,a_9+a_{10}+a_{13})\ \ge\ 15 .       \tag{2}
$$
After the common $\pi^{-3}$ the result belongs to
$\mathbb Q+\mathbb Q\log 2+\mathbb Q\pi^2$. The $\log 2$ terms vanish
on this face.

## 1. Exponents and signs

Take the supporting face minimizing the dot product of ordinary
exponents with
$$
  w=1000(\mathbf1_{\{0,1,2,5,8,11\}}-\mathbf1_{\{13,14\}})
                                   +\mathbf1_{\{3,4,12\}} .
$$
On the six labels supported on the core the successive lower bounds
and numbers of signed partitions reaching the bounds are
$$
\begin{array}{c|rrrrrr}
 (i,\text{word}) &(176,0312)&(177,0312)&(177,0231)&(178,0312)&
                           (178,0231)&(179,0312)\\ \hline
 \text{lower bound}&-4000&-1999&-1999&-3000&-3000&1\\
 \text{partitions}&8&12&12&2&2&4
\end{array}
$$
At $-4000$ the [computed polynomial](stars.py) of graph 176 is
$$
 -\frac1{3840} T_2^2 (T_1+T_2)^4
       T_6^2T_9^2(T_6+T_9)^2 T_7^4T_{10}^4 T_{13}^5 T_{14}^5.       \tag{3}
$$
Its two nonzero weights in [the shifted list](smaller.jsonl) are
$-504,-10$. To reproduce the calculation take all minimum-cost
terms in each current and covariance numerator of
[the partition formula](periods.md#2-rational-construction-of-the-output),
using the tree cuts and signed five-set minors of
[the leading-term rule](periods.md#3-computed-position-integrals-and-a-collected-extremal-term).
Multiply at the minimum total cost, retaining **all** ties in the
pairings, partitions and fraction averages. A cancellation can
only raise the bound. The leading denominator before taking its
sixth power is
$$
       T_7T_{10}T_{13}T_{14}(T_1+T_2)(T_6+T_9).
$$
Exact polynomial division, including the radial factor, gives (3).
An [independent calculation](../../../../notes/reviews/2026-12-14-stars.md)
uses the unreduced nineteen-segment determinant.

## 2. A six-vertex network

Put $q=15/2$. All scalar integrals here use log volume on a
section fixing one length to one. Thus an ordinary exponent
$a_i-1$ becomes $a_i$. The denominator is the cotree polynomial to
power $q$ and $\sum_i a_i=45$. Combine lengths $0,1,2,5$ into
$$
        r=T_0+T_5+\frac{T_1T_2}{T_1+T_2}.
$$
The cotree polynomial equals $T_1+T_2$ **times** the tree
polynomial of the following network. Each two-digit entry in
the second row denotes an undirected link.

| Variable | $r$ | 3 | 4 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Link | 02 | 12 | 01 | 35 | 05 | 03 | 34 | 24 | 23 | 13 | 14 | 15 |
| Power for (3) | $5/2$ | 1 | 1 | $n$ | 5 | 1 | $8-n$ | 5 | 1 | 1 | 6 | 6 |

One can check the identity directly on trees. When 02 is
present take the product with
$(T_1+T_2)(T_0+T_5)+T_1T_2$ in place of $r$.
Otherwise multiply by $T_1+T_2$. These give each of the 1,104
cotrees once. The script tests equality of the two lists with
multiplicities.

For general powers put $h=a_1+a_2-q$. The new power of $r$ is
$a_0+a_5+h$ and the integrated multiplier is
$$
   \mathrm B(q-a_2,q-a_1)
       \frac{\Gamma(a_0)\Gamma(a_5)\Gamma(h)}{\Gamma(a_0+a_5+h)}.
$$
Indeed take $p=T_1/(T_1+T_2)$ and $R=T_1T_2/(T_1+T_2)$. The two
log measures become $dR/R$ times $dp/(p(1-p))$. Integrate $p$
and then the simplex at fixed $r$ for the three lengths $T_0,T_5,R$.
Convergence implies all beta and simplex arguments are positive.
This also follows directly by holding the merged length bounded
above and below. Choose the fixed edge outside these changes.

For (3) sum over $a_1=1+k,\ a_2=7-k$ with weights $\binom4k$.
The beta sum equals $\mathrm B(1/2,5/2)=3\pi/8$ by the binomial
theorem, and the simplex factor is $4/3$, giving $\pi/2$.
Denote the remaining network integral in the table by $I_n$.
The values $n=3,4,5$ have weights $1,2,1$. Swapping $0,2$ and
$4,5$ simultaneously gives $I_3=I_5$. The sought geometric
integral before the rank weights and $\pi^{-3}$ is therefore
$$
                        -\frac{\pi}{3840}(I_4+I_5).                \tag{4}
$$

## 3. Elimination of a triangle and the value of $I_4$

Suppose a vertex has three incident conductances $t_i$, powers
$\alpha_i$ and sum of powers $S$. Replace the star by a link
between each pair of neighbours. The link opposite $i$ has
conductance $r_i=t_jt_k/\sum t$. By the Schur complement the
tree determinant acquires the factor $\sum t$ on removing the
star, meaning that the old determinant is this factor times
the new one. Set $\Delta=r_1r_2+r_1r_3+r_2r_3$. Then
$t_i=\Delta/r_i,\ \sum t=\Delta^2/(r_1r_2r_3)$.
The absolute logarithmic Jacobian is one, since the derivative
of the inverse transformation is minus the identity plus three
equal rows whose row sum is two. Thus
$$
           (\textstyle\sum t)^{-q}\prod_i t_i^{\alpha_i}
                   =\Delta^{S-15}\prod_i r_i^{q-\alpha_i}.          \tag{5}
$$
For nonnegative integer $S-15$, expand the power. Merge any
two parallel links of powers $b,c$ into one of power $b+c$,
taking the factor $\mathrm B(b,c)$ from their relative length.
One may fix an unaffected link, or choose any surviving section
by homogeneity. All terms have nonnegative integrands.

For $I_4$ remove vertices $5,4,1$ in that order. Each time $S=15$.
The incident powers at the first two steps are $4,5,6$ and those
at the third are $9/2,9/2,6$. The last triangle has link powers
$4,11/2,11/2$. Its integral is $\prod_i\Gamma(q-a_i)/\Gamma(q)$
by inversion of the three conductances and the beta integral.
Including the nine merge factors gives
$$
                            I_4=\frac{32\pi^2}{657029748375}.         \tag{6}
$$

For $I_5$ remove vertex $5$, now with $S=16$. The three terms
of $\Delta$ give three networks. In each network $1,2,3$ form
a triangle with two additional vertices $0,4$, each connected
to all three, with no link between them. More generally (2)
allows a removal at $5$ or, after the same reflection as in
§2, at $4$. The three powers at $0$ all belong to
$\mathbb Z+1/2$ since one link comes from $r$ and two are
merged. Those at $4$ are integers. The remaining links
$12,23,13$ have respectively integral, integral and
half-integral powers. Each beta merge in this first removal
pairs an integer with a half-integer, giving a rational factor.

## 4. An odd-dimensional two-triangle integral

Apply the [Gaussian identity](../cartan/riesz_mesh.md#proof-of-the-two-bounds)
to each remaining tree integral. If the remaining powers are $b_e$,
the prefactor is $\prod_e\Gamma(b_e)/\Gamma(q)$. Pin
$x_1=0,\ x_3=e$ with $e$ a unit vector in dimension 15. Integrate
the other three points with measures $d^{15}x/\pi^q$ and insert
$|x_i-x_j|^{-2b_{ij}}$ for each link. The identity follows by
introducing Gaussians for the grounded determinant, then absorbing
the squared radius of the point at 3 into all conductances.
The radial normalization gives $1/\Gamma(q)$.

For fixed $x_2$ integrate $0$ and $4$ independently. In either
triangle write $\alpha_i$ for its three leg powers in the order of
their endpoints $3,1,2$, and $d_i$ for the corresponding opposite
distances
$$
                 A=|x_2|,\qquad B=|x_2-e|,\qquad 1.
$$
We give the formula also when the sum $S$ is large. Set
$\delta=15-S$ and choose a nonnegative integer $m$ with
$\delta+m>0$. For $I_5$ use $m=0$ throughout.
Use Schwinger parameters for the three powers and perform the
point Gaussian. This gives (5) with exponential
$\exp(-\sum_i r_id_i^2)$ and factor $1/\prod_i\Gamma(\alpha_i)$.
Write
$$
       \Delta^{-\delta}=\Delta^m
          (r_1r_2r_3)^{-\delta-m}
          \left(\sum_i r_i^{-1}\right)^{-\delta-m}.
$$
For each term $r^\ell$ of $\Delta^m$ include its multinomial
coefficient. After a Laplace integral in $u$ for the last factor
there are three independent radial integrals of orders
$$
             \nu_i=q-\alpha_i-\delta-m+\ell_i\in\mathbb Z+1/2.
$$
They have the elementary form
$$
 \begin{aligned}
 &\int_0^\infty r^{\nu-1} e^{-r d^2-u/r}\,dr\\
 &\qquad=\sqrt\pi\,u^{\nu/2-1/4}d^{-\nu-1/2}e^{-2d\sqrt u}
       \sum_{j=0}^{n}\frac{(n+j)!}{j!(n-j)!}(4d\sqrt u)^{-j},
       \qquad n=|\nu|-1/2 .
 \end{aligned}
$$
For $\nu=1/2$ substitute $r=y^2/d^2$ and then use
$y-d\sqrt u/y$ as Gaussian coordinate, where the odd part of
the Jacobian integrates to zero. Differentiation in $-d^2$
raises $\nu$ by one and yields the displayed coefficients by
induction. The substitution $r\mapsto u/(d^2r)$ gives negative
orders.

For each triple $0\le j_i\le n_i$ put $l=\sum_i j_i$, $p=6+m-l$.
After $y=2\sqrt u$, the new integrand in $y$ has power $p-1$
because $\sum_i\ell_i=2m$. Positivity and convergence force
$p>0$. The triangle value is the sum of the following terms,
including the above multinomial coefficients if $m>0$,
$$
 \boxed{\displaystyle
 \frac{\pi^{3/2}}{\Gamma(\delta+m)\prod_i\Gamma(\alpha_i)}
     \frac{2^{1-p-2l}\Gamma(p)}{(1+A+B)^p}
     \prod_i\frac{(n_i+j_i)!}{j_i!(n_i-j_i)!}
                     d_i^{-\nu_i-1/2-j_i}.}                         \tag{7}
$$
This computation uses a positive Laplace integral at every step.
In particular one can take $S\ge15$ even for three half-integers
without continuing an individual divergent radial moment.

For the last point decompose along $e$ and its fourteen
perpendicular coordinates. If the latter have radius $\rho$, then
$$
  \rho^2=\frac{((A+B)^2-1)(1-(A-B)^2)}4,\qquad
  \frac{d^{15}x_2}{\pi^q}\ \longrightarrow\
    \frac{2AB}{\sqrt\pi\,\Gamma(7)}(\rho^2)^6\,dA\,dB .
$$
Indeed the two-coordinate Jacobian is $AB/\rho$. Write
$A=u+v,\ B=u+1-v$, so $u>0,\ 0<v<1$, the Jacobian is two and
$\rho^2=4u(1+u)v(1-v)$. After the powers $A^{-2b_{12}}B^{-2b_{23}}$
all remaining integrations have the form
$$
 J(a,b,c)=\int_0^\infty\!\!\int_0^1
   \frac{u^6(1+u)^{6-c} v^6(1-v)^6}{(u+v)^a(u+1-v)^b}\,dv\,du .       \tag{8}
$$
Here $a,b$ are the sums of the distance exponents in the two
denominators of (7) plus $2b_{12}-1,2b_{23}-1$ respectively,
and $c$ is the sum of the two $p$ values.
All three exponents are integers. For each pair of terms the
net power of two from (7), the perimeter, the Jacobian and the
radius factor is $2^{-8-2m_1-2m_2}$ since each $p+l=6+m$.
Here $m_1,m_2$ are the two choices of $m$, both zero for $I_5$.
The six leg gamma factors cancel against the Gaussian prefactor.
The remaining gamma factors involve only integers except for
$b_{13},q$ and one of the two $\delta+m$. Hence, including the two
$\pi^{3/2}$ of (7) and $1/\sqrt\pi$ from the last angular measure,
the multiplier is a rational number times $\pi^2$.

## 5. Endpoint arithmetic

In (8) first expand $v^6(1-v)^6=(A-u)^6(1+u-A)^6$.
Use $A+B=1+2u$ for polynomial division or for partial fractions.
When both residual exponents $h,b$ are positive, the coefficient
of $A^{-d}$, $1\le d\le h$, in $A^{-h}B^{-b}$ is
$$
     \binom{h+b-d-1}{b-1}(1+2u)^{d-h-b}.
$$
The other terms use the interchanged pair. Each of $A,B$ runs
between $u,1+u$. Substitute $t=u/(1+u)$ after integration.
This leaves rational functions with poles in $0,1,-1$ times
$1$ or $-\log t$. The endpoints are integrable after summation.
One can evaluate the constant terms on $[\varepsilon,1-\varepsilon]$
separately since the integral is convergent.

For completeness the constant term for $t^k$ times
$(-\log t)^j$, $j=0,1$, is $(k+1)^{-1-j}$ for $k\ne-1$ and zero
otherwise. For $(1-t)^{-k},\,k\ge1$ without the logarithm use
$1/(1-k)$ or zero at $k=1$. With the logarithm use $\pi^2/6$
at one and
$$
         \frac{1/n-\sum_{i=1}^{n-1}1/i}{n},\qquad n=k-1>0 ,
$$
from the expansion of $-\log(1-(1-t))$, summing
$1/(j(j-n))$ over $j\ge1,\ j\ne n$. For $(1+t)^{-k}$ let
$L_1=\log2,\ L_k=(1-2^{1-k})/(k-1)$ for $k>1$ be the
integrals without the logarithm. With the logarithm use
$\pi^2/12$ at one and $\sum_{i=1}^{k-1}L_i/(k-1)$ for $k>1$
by integration by parts. This proves the ring assertion in
(2) after including the $\pi$ from the fusion in §2.

Here are the [three contributions](stars.json) to $I_5/\pi^2$.
The triple at vertex 4 is always $(3,6,5)$. Each row uses the
coefficient basis $1,\log2,\pi^2$.

| Powers at 0 | Distinct moments in row | Constant | $\log2$ | $\pi^2$ |
|---|---:|---:|---:|---:|
| $(5,9,5)/2$ |24| $391797598/281584177875$ | 0 | $-293291/2080391040$ |
| $(7,9,5)/2$ |16| $-1838246708/2488749046875$ | 0 | $720799/9631440000$ |
| $(7,7,5)/2$ |20| $996300106/11732674078125$ | 0 | $-6659/773955000$ |

The union contains 36 moments. An
[independent evaluation](../../../../notes/reviews/2026-12-14-star-periods.md)
uses opposite integration order for all of them. Adding (6) and restoring (4)
and the rank weights gives (1). To check all steps for this face
with Python and python-flint run

~~~sh
python3 -B stars.py | cmp - stars.json
~~~
