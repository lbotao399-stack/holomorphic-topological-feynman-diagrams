# The image from two simultaneous supports

Write $f=F_0$, $A=F_1$ for the constant and linear Taylor coefficients of the closed two-form. Use the absolute jet differential at unit coupling. All groups include linear vector fields and the support degree. Let $H^d_{f,A}$ denote cohomology supported at $f=A=0$ and $H^d_A$ support at $A=0$ alone. For the physical obstruction take odd $T=2k-3\ge11$, ordinary degree $d=T+12$ and principal weight $P=5T$. We give a finite chain map computing
$$
                     H^d_{f,A}\longrightarrow H^d(E(5|10)).
$$
It discards every Laurent term with combined excess greater than $32$. It includes both the connecting map and all higher jets. Separately the source can be reduced to a signed positive-jet calculation, with only nine orders needing an additional puncture test. These results do not imply that the remaining image vanishes.

## A finite Laurent complex

Order the $50$ coordinates of $f,A$ and take the augmented Čech complex. In each bidegree the termwise Čech cohomology has just the all-negative Laurent row with support shift fifty. The projection to this row is a chain comparison, since taking a derivative or multiplying by a polynomial cannot create a negative exponent where there was none. The cover degree is bounded. Use the action of $Q$ by the quotient rule followed by discarding every monomial with some nonnegative coordinate exponent.

Write the degrees in $f,A$ as $-10-b,-40-a$ with $a,b\ge0$. Let $5-j$ count translations, $l$ count traceless linear vectors and $n$ count the remaining Taylor letters, $X_i,F_i$ with $i\ge2$. Denote the principal cost of those $n$ letters by $w$. Directly,
$$
 \begin{aligned}
 d&=5-j+l+n-a-b,\\
 P&=w-40+2j+b-a,\\
 2n\le w&\ \Longrightarrow\
 a+3b+4j\le P-2d+50+2l=3T+26+2l .
 \end{aligned}
$$
Here $l\le24$. Thus every required row is finite, including the adjacent rows obtained with their own $d$. The differential has an increasing filtration by $a+b+j$. The only term that can increase $a+b$ is transport of $A$ by a translation with $F_2$, decreasing $j$. The Pfaffian on translations increases $j$ while lowering $b$ by two. All remaining terms preserve or lower the filtration index. No truncation in jet order beyond the weight equation is needed.

## The connecting map on representatives

For any ordered coordinate list of length $N$ use the standard augmented Čech signs. On a component indexed by a subset $I$ the internal differential is $\widetilde Q=(-1)^{|I|}Q$ and the Čech differential is $\delta$. Write $\pi$ for projection from the top component to the all-negative quotient, $\iota$ for the monomial lift into that component, and $h$ for the following degree-minus-one contraction on the Čech factor. On a Laurent monomial choose the least index with nonnegative exponent. If it occurs in $I$, delete it with the exterior sign. If it does not occur, or there is no such index, the result is zero. Then
$$
             \delta h+h\delta=1-\iota\pi .
$$
This follows on each monomial from the exterior contraction identity. The all-negative monomials occur only in the top component.

The lift and its ordinary restriction are
$$
 \begin{aligned}
 J&=\sum_{\substack{0\le r\le N\\\text{Čech descent}}}
                   (-h\widetilde Q)^r\iota,\\
 U&=\operatorname{pr}_{\varnothing}J
      =\operatorname{pr}_{\varnothing}(-h\widetilde Q)^N\iota .
 \end{aligned}                                                   \tag{1}
$$
Indeed $J=\iota-h\widetilde QJ$. With $D=\delta+\widetilde Q$ and $Q_L$ the Laurent differential including the top sign, one gets
$$
 DJ=(1-\delta h)\widetilde QJ
   =\iota Q_L-h\widetilde QDJ .
$$
This gives $DJ=JQ_L$ and $\pi J=1$. Hence $U$ is precisely the support-to-ordinary map. Taking the cone of $U$ computes the punctured complex. In particular the map from punctured degree $d-1$ to support in degree $d$ reads the support component of a cone cocycle, up to the common cone sign. Its image consists of the Laurent classes whose (1) is an ordinary boundary.

Apply (1) to $N=50$. Equivalently take support in $f$ first and keep its ten-coordinate Laurent row. Use (1) with $N=40$ on $A$, with the Laurent action on $f$ retained. This gives the map to $H^d_{f=0}$, which [maps isomorphically](../origin/puncture.md) to ordinary cohomology. Reversing these two supports computes the same composite by the commuting augmented complexes, with even support shifts. This does not require a choice of primitive on the puncture. For instance if $K$ is a matrix whose columns span the kernel of $Q_L$ in the simultaneous row and $M$ is the ordinary incoming differential, the desired image dimension is
$$
                     \operatorname{rank}[\,M,\ UK\,]-\operatorname{rank}M .
$$
One may use the full finite spaces here without taking invariants: the linear-field action on ordinary cohomology is null by Cartan insertion. If one takes invariant source classes, the image is unchanged by reductivity and equivariance on cohomology. The ordering in (1) need not itself be invariant.

## A pole bound on the actual map

Every nonzero term contributing to $U$ removes the coordinates in decreasing order $N,\ldots,1$. A removed coordinate cannot acquire a new pole under the polynomial differential. If it is the smallest nonnegative index at the next step, $h$ returns zero. Thus each new removed index must be smaller than every previous one and the full list is forced.

Choose the first eighteen directions to be the common-factor subspace
$$
     f=dz\wedge\eta,\qquad A=dz\wedge dR ,
$$
with $\eta$ constant horizontal and $R$ any quadratic modulo $z^2$. Its dimension is $4+14$. Every two such directions wedge to zero. Complete to a basis respecting the separate constant and first-jet spaces. Use the **remaining pole order**, the sum of the magnitudes of the negative exponents. Each application of $Q$ can remove at most two units. At the final eighteen steps all remaining poles are in the indicated subspace. The only quadratic term in two form letters is the Pfaffian, and its part with both in this subspace vanishes. Those steps therefore remove at most one unit each, even if a previously cleared coordinate reappears in the numerator. The initial pole order is $50+a+b$ and the final one zero, so
$$
             50+a+b\le 2\cdot32+18,\qquad a+b\le32.              \tag{2}
$$
In the $A$-only transfer take the fourteen linear directions last to get $a\le26$. In the $f$-only transfer the four constant directions give $b\le6$. More sharply, in $f$-only descent every effective $Q$ term must multiply by an $f$ coordinate, and none can introduce a new translation. The quadratic $f$ term removes one translation. Hence $b\le5-j$ there.

Formula (2) is a bound on the operator on each representative. One must still compute cocycles in the full Laurent row. Discarding high-pole terms before imposing closure can change the image.

## Reversing the supports

Use the exact sequence
$$
 H^{d-1}_{A=0}(f\ne0)\longrightarrow H^d_{f,A}
            \longrightarrow H^d_A\longrightarrow H^d_{A=0}(f\ne0).
                                                               \tag{3}
$$
By the [residue comparison](shifted.md) the middle map is an isomorphism outside $25\le T\le41$. At the other nine physical orders the image in ordinary cohomology is still exactly the $A$-transfer (1) on the kernel of the last restriction. The earlier connecting classes in (3) have zero ordinary image.

There is a further reduction of $H^d_A$ at every physical order here. In the [positive-jet quotient](../origin/positive.md) replace the polynomial first-jet variables by the all-negative Laurent module in $A$. Count its degree $-40-a$ in the signed positive length $m$, along with all $X_i$ for $i\ge1$ and all $F_i$ for $i\ge2$. Take total derivatives and the ten $D_i$ by the quotient rule followed by projection to all-negative powers. Call the resulting quotient before the positive bracket $B^{\rm L}_m(P)$. Thus one first divides by total derivatives and then by the sum of the ten operator images, taking special-linear invariants afterwards. The remaining differential is the positive-jet bracket, including the linear-field action on the Laurent factors. Then
$$
 H^{T+12}_A\cong H^{T-33}(B^{\rm L}(5T)).
                                                               \tag{4}
$$
In particular the three signed lengths are $T-34,T-33,T-32$.

Here are the details. With $f$ polynomial and $A$ supported, filter by signed $m$. The differential either preserves $m$ or raises it by one. At degree $D$ one has $m\le D-40$. Elements are finite sums even though there is no uniform lower bound in $m$. The successive filtration reductions start at the least length in an element and terminate at the upper bound. At fixed $m$, auxiliary degree bounds all jets. Indeed with $s$ translations, $n$ counted letters outside the Laurent factors and cost $w$ on them, the auxiliary degree is $H=m+w-a-s$ and $m=n-40-a$. Since $w\ge2(n-24)$ this bounds $n$ and hence $a$. For the localized calculations any extra Čech degree is bounded too.

At fixed $m$ the top translation comparison remains valid at **every** signed length. In the differential pairing write $r$ for the forty dual variables of $A$, so $-\partial_A$ acts by multiplication by $r$. The five total derivatives on this module are the ordinary transports on the other jets minus the five scalar multiplications
$$
                  v\longmapsto\langle r,\partial_v F_2\rangle .
$$
These scalars form a regular sequence in $r,F_2$. For any nonzero direction $v$ the derivative from closed quadratic to closed linear forms is onto: take a homogeneous quadratic one-form primitive of the prescribed linear two-form, integrate it along $v$, then apply the spatial exterior derivative. Thus at $r\ne0$ the five equations are independent in $F_2$. At $r=0$ the codimension is forty. Height five in the polynomial ring proves regularity. Filter by $r$ degree minus translation count so the scalar Koszul part acts first. The other transports preserve $r$ degree while adding a translation. Boundedness at fixed length and auxiliary degree gives the top translation result. Taking this transport first in the fixed-length complex uses the filtration by $f$ degree as in the polynomial comparison.

Consequently ordinary fixed-length cohomology here starts at $D=m+45$, and the further $f$-supported row ends at $m+45$. In the $f$ puncture the supported linear pairs of the [residue calculation](shifted.md#the-two-sorts-of-linear-pairs) have zero signed length and character, shifting degree by $52$. The argument for the [fixed-length estimate](../origin/positive.md#one-length-on-the-puncture) therefore gives
$$
             m\ge0,\qquad D\le m+60-T
$$
after invariants. For $T\ge17$ the puncture vanishes at $m+44,m+45$ and above. For $T\le15$, in the three needed degrees and lengths $m\le T-32<0$ it vanishes by the first condition. This proves the diagonal comparison, including the ten-operator product, in all required lengths. Higher length arrows are excluded by the diagonal in the three adjacent degrees. On the further $f$ support the top translation term times the simple $f$ pole has only the positive-jet bracket left, exactly as in the ordinary positive proof. Naturality of the support comparison proves (4). The signed quotient is not a restriction to a particular higher Taylor background.
