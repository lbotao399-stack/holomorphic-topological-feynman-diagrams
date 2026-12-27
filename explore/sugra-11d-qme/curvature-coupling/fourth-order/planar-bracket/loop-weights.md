# The four- and six-loop weights are fixed by the two-loop weight

In the [planar scalar master equation](all-orders.md#the-scalar-equation), multiply the two-loop term by a constant $t$, leaving the graph integrals and the tree normalization fixed. Allow arbitrary constant multipliers of the other geometric loop orders. Solvability through cubic order in the normal invariant $V=(\operatorname{tr}M^3)^2$ forces the multipliers
$$
  \boxed{\qquad
  \begin{array}{c|ccc}
    \text{geometric loops}&2&4&6\\ \hline
    \text{multiplier}&t&t^2&t^3
  \end{array}\qquad}                                                \tag{1}
$$
Conversely these multipliers suffice through that order. This holds for local odd scalar cubics with $[x]F=1$, $[x^3]F=sd$, where $x$ is the planar area, $s=\lambda g$ and $d=-\operatorname{tr}M^2/2$. It suffices to test at one fixed $sd>0$. The four-loop constraint also holds at $d=0$, $s\ne0$.

The same constraint holds in [rank-one five-dimensional Chern–Simons theory](triality.md) for the normalized interaction at fixed $\sigma_2=24sd>0$, expanding in $\sigma_3^2=-1536s^3V$. In the original normalization $t=1$. Neither of the higher weights can be adjusted independently by changing the higher cubic vertices. This is a constraint on weighting the existing kernels. It introduces no extra equation for the eleven-dimensional couplings $g,\hbar,\lambda$.

## Four evaluations that cancel every cubic tree

Use the squared pair differences $u,v,w$ of the [real four-wave calculation](real-channels.md#all-real-shapes). For $u>v>w\ge0$ take
$$
 (x,y,z)=\tfrac12(\sqrt v-\sqrt w,\sqrt u+\sqrt v,\sqrt u-\sqrt w).
$$
The balanced momenta are $(1,0),(0,x),(-y/x,-z),(y/x-1,z-x)$. For an odd area multiplier $F$, the product
$$
 B(u,v)=F\big((\sqrt u+\sqrt v)/2\big)F\big((\sqrt u-\sqrt v)/2\big)
$$
is independent of the square-root choices and skew under exchange. Thus the binary Jacobiator is
$$
 \mathcal J(F)(u,v,w)=B(u,v)-B(u,w)+B(v,w).
$$
For a four-wave term $K$ take a fourth square $z_0$ with $u>v>w>z_0\ge0$. Use the alternating sum
$$
 K(u,v,w)-K(u,v,z_0)+K(u,w,z_0)-K(v,w,z_0).                    \tag{2}
$$
On $\mathcal J(F)$ the six products cancel pairwise at every momentum scale. Polarization gives the same cancellation for two different cubic factors.

For homogeneous local symbols, the kernel of (2) **equals** the span of all such polarized trees. Indeed, setting $z_0=0$ in a vanishing (2) recovers the displayed three-term form with $B(u,v)=K(u,v,0)$. For arbitrary skew polynomial $B$, the polynomial $B((x+y)^2,(x-y)^2)$ is symmetric in $x,y$ and odd separately in each. It is therefore a sum of symmetric products of odd powers. Conversely each such product gives a polarized tree.

At curvature order $k$ the squared-variable degree is $k+1$. A basis consists of alternants of three monomials with distinct exponents $0\le i<j<l$, $i+j+l=k+1$, by [four-wave symmetry](projections.md#the-remaining-two-coordinates). Terms with $i=0$ span the kernel. The other terms give independent four-variable alternants, with the added exponent zero. At $k=6,7,9$ this leaves respectively $1,2,4$ independent conditions invisible to all cubic changes.

## Four loops at finite area

For $K_6=(384/\pi)^2\mathcal O_4(x)$, take the [unmarked four-loop integral](soft_distinct.md). Let $\Delta_4$ be the product of the six earlier-minus-later differences of $(u,v,w,z_0)$. Applying (2) to $K_6$ gives exactly
$$
 -\frac{1643620469}{87309102225945600000}\,
       \Delta_4\,(u+v+w+z_0).                                  \tag{3}
$$
For example, the [integrated projections](projections.md#the-remaining-two-coordinates) use the basis $\Delta(P^4,P^2Q,PH,Q^2)$ with $\Delta=(u-v)(u-w)(v-w)/64$. Applying (2) to those four elements gives $\Delta_4(u+v+w+z_0)(3,-3,15,0)/64$. The unknown cubic column cancels. The dressed two-loop term has the opposite result.

At the next order the [once-marked contribution](projections.md) $K_7$ gives, with $P=u+v+w+z_0$ only in this formula,
$$
 -\frac{\Delta_4}{861017883876767611575060480000000}
 \left[
 1572318561994040936276\,(u^2+v^2+w^2+z_0^2)
 +297925392201315345129\,P^2
 \right].                                                    \tag{4}
$$
Both cubic columns vanish under (2). In particular (3) and (4) are rational even though the four-loop cubic has a nonzero $\pi^2$ coefficient.

## Six loops without the six-loop soft period

For the [large-area four-wave identity](ray-six.md) write the four initial square roots in descending order. Let the largest equal $L$ and the other three be the successive choices of $X+Z$ and $X-Z$ in the first three evaluations. For each triple take $X+2Y+Z$ equal to its largest root and $X\ge Z$. At common area scale $R$, the four momenta are scaled by $\sqrt R$. Use
$$
 a=\sqrt{6sd}>0,\qquad v=\frac{sVR^2}{6d^2}
$$
where $v$ now denotes the profile variable. Apply (2) to the **undivided** terms, multiply the entire expression by $4a^2 e^{-aRL}$, then let $R$ tend to positive infinity coefficientwise in $v$. The fourth evaluation has a strictly smaller exponential rate and vanishes. For square roots $6,4,2,0$ the signed gaps are
$$
       +(3,1,1),\qquad -(2,1,2),\qquad +(1,2,1),\qquad -(1,1,1).
$$

For the first three evaluations the products in [the angular basis](ray-six.md) are the pairs $(p,q),(p,r),(q,r)$, where $p,q,r$ are $L^2$ minus the respective smaller squares, divided by four. In particular $p<q<r$. The common normalization above restores the factor $XZ=q-p$ on the first term and the corresponding differences on the others. If a normalized column is $(A,B,C,D)$ in the basis $(L^4,L^2(p+q),p^2+q^2,pq)$, its undivided value is
$$
 (q-p)\left(AL^4+BL^2(p+q)+C(p^2+q^2)+Dpq\right).
$$
The three signed values reduce to
$$
                 (q-p)(r-p)(r-q)\,(D-C).
$$
The first three differences of powers cancel, leaving the coefficient of $pq(q-p)$ alone. At degree three in $v$ the [integrated columns](ray_six.log) give

| Term | $D-C$ |
|---|---:|
| Binary | $0$ |
| Dressed two loops | $\dfrac{3368861}{4353496875}-\dfrac{198312859}{2615348736000}\pi^2$ |
| Dressed four loops | $\dfrac{2234353693987}{35867639808000}\pi^2-\dfrac{47487070466873}{77234517360000}$ |
| Bare six loops | $\dfrac{237136520888221}{386172586800000}-\dfrac{3124287564689}{50214695731200}\pi^2$ |

The last line is minus the sum of the preceding two geometric terms. Both the new cubic coefficient $L_3$ and the product $L_1L_2$ cancel separately. In particular
$$
       -4111142<10^{12}(D-C)_{\text{six loops}}<-4111141.         \tag{5}
$$
This signed moment of the bare integral is fixed exactly without evaluating its soft period. At the four displayed shapes the multiplier of (5) is $12$. Using $t$ here for the real deformation in the five-dimensional family, take $\sigma_3^2=\sigma_2^2 t^2/R^2$. Then $v=-t^2/16$. The corresponding limiting bare coefficient of $t^6$ lies strictly between $12044/10^{12}$ and $12045/10^{12}$. Its sign therefore holds at every sufficiently large finite $R$. The four-term cancellation of the binary part holds identically at each such $R$.

## Necessity and sufficiency of (1)

Compare a putative solution to the [known scalar solution](all-orders.md) evaluated at $tV$, with $t$ again the two-loop multiplier. With the normalized linear and cubic powers, equality of binary Jacobiators through any order forces equality of the multipliers $F$ through that order. Indeed, on the soft frame $(x,y,z)=(\tau,y,2\tau)$,
$$
 [\tau^3]\mathcal J(F)=F''(y)-6sd F(y).
$$
The difference at the order in question has zero value and first derivative at $y=0$. The homogeneous differential equation therefore forces that difference to vanish as a formal series.

At $V^0$ both cubics are the same Moyal series. At $V^1$ their loop sources are equal, so the soft equation again gives identical cubics through $V^1$. At $V^2$ the dressed two-loop terms now agree. The only possible difference besides the binary term is the change of the four-loop multiplier from $t^2$ times the same bare kernel. Apply (2). Its lowest area degree is fourteen and (3) is nonzero. Thus the four-loop weight is forced, and then the cubics agree through $V^2$. At $V^3$ all lower-loop insertions consequently agree. Apply (2) again. The bare six-loop moment (5) is nonzero, forcing the six-loop multiplier to be $t^3$. The argument uses only the canonical equation to evaluate the geometric kernels. No consistency of an independently reweighted graph expansion is assumed.

This also allows momentum-independent multipliers that are formal series in $V$. Use $t=t(V)$ and compare to the same substitution. At $V^3$ a linear mismatch of the four-loop multiplier from $t(V)^2$ would contribute (3) in area degree fourteen. The bare six-loop kernel starts at degree twenty. Thus the four-loop multiplier agrees through its linear term, and the six-loop multiplier agrees through its constant term. These are exactly the orders visible through $V^3$.

## Replay

The [check](loop_weights.py) applies (2) to the exact finite-area coefficient tables, recomputes the two-loop moments, reconstructs the four-loop square from the four integrated probes and verifies the signed six-loop result with rational bounds on $\pi$.

~~~sh
python3 -IB loop_weights.py | cmp - loop_weights.log
~~~
