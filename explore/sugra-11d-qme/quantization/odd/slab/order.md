# The determinant-three wall and the pure-vector term

Use the [two-end transfer](transfer.md) with the [calibrated lower wall](../../wall/initial.md) at $g=1$. The order of a bulk vertex is its inverse determinant exponent $n$ in [the wall calculation](../../wall/heat.md#solving-the-equations-in-the-order-detected-at-the-wall). It is also the order of a wall vertex of length $2n+3$. Use $N$ for the sum of these orders plus the loop number of the transferred graph. The transferred action at $N$ has true length $2N+3$. Thus $N$ is the [Type I order](../../../../type-i/exceptional/third.md) minus the number of vector arguments.

## Counting the interval legs

In a connected graph let $l$ be the loop count, $a$ the number of wall vertices, $b$ the number of bulk vertices and $o,c$ the numbers of open and closed edges. In this count only, $b$ denotes a number. Put $e=c+o=b+a+l-1$. Let $r,h,q$ count external harmonic potentials, vectors and gauge fields. Each potential is either external or paired by a closed edge, so the sum of the bulk potential counts $w$ is $c+r$. A closed edge supplies one real differential and each harmonic potential supplies $dx$. After the $b$ real integrations the time degree is $5l+c+r-b$. For the unmarked transfer this gives
$$
               b+o=5l+r .
$$
Using the [wall length and derivative table](../../wall/heat.md#solving-the-equations-in-the-order-detected-at-the-wall),
$$
 \begin{aligned}
 h+r+q &=2\sum_{i\ \mathrm{vertices}} n_i+4b+3a-c-r-2e=2N+3,\\
 \text{derivatives on vectors, potentials and gauge fields}
          &=5N+h+c-(c+r)=5N+h-r,\\
 \text{power of }t\text{ after division}
          &=h+r+q+2e-3b-2a+3l-o-1=2N-r .
 \end{aligned}                                                     \tag{1}
$$
For one defect insertion increase the length by one and keep the other two results. The same length follows directly for the graph with one heat mark from $b+o=5l+1+r$. At fixed $N$ there are finitely many graphs, since $0\le l\le N$ and all vertices have valence at least three.

The external potential is defined modulo gradients by [strict restriction](../../wall/heat.md#strict-restriction). Return to $b=\partial C$ for its field strength. Counting the remaining derivatives on $b$ gives $5N+h-2r$. At $N\ge2$ the vector and gauge slots can be taken positive. For the higher vertices this follows by inserting a constant in their integrated symbols, which gives zero also on the derivatives contracted with other vertices. At a wall gauge transport vertex the constant gauge test gives a divergence, and the constant vector gives gauge transport. The wall gravity vertex kills a constant vector by transversality. A constant in the pure gauge cubic gives a constant adjoint action. A constant vector in the bulk cubic gives transport on the paired potential and vector.

In the last three bilinear operations two internal edges compose to a heat form depending only on their sum by the [semigroup identity](../../wall/heat.md#relative-tests-in-the-wall-operation), also on the finite interval. Their split supplies no time differential, excluding top degree. With just one internal edge the complex bridge has time-independent current. An open edge has no other row. An integrated bulk potential end with free tangential vector requires its position differential. At an integrated vector end with external harmonic potential the scalar time part of the real propagator has zero integral over the vector position. Indeed it is a sum of cosines of strictly positive frequency in that position, or equivalently the real homotopy has zero mean on the absolute side. This proves all the constant tests on graphs with edges. A single initial cubic is of order zero. For the simultaneous restrictions and the passage from potentials to $b$, the Koszul weight of (1) is $5(N+h)$ including the intrinsic weights $4$ on a vector and $2$ on a two-form. This exceeds $5+5h$ for $N\ge2$, as required by the [integrated comparison](../../wall/current.md#integration-and-gradient-shifts).

## Cubic and quintic terms

On a tree the complex current block has degree zero. Every edge must supply its time differential through the real propagator. Consequently $o=0$, and every bulk vertex has one external $dx\,C$. The real homotopy from zero to infinity is the [mean-zero contraction](../../../walls/slab.md#strict-interval-action). This follows either by the eigenmode integral or by applying $d_x$ to the integrated kernel, which gives the identity minus harmonic projection. For a nonconstant mode of eigenvalue $\pi^2 m^2$ the scalar integral before applying the adjoint is $1/(\pi^2m^2)$.

At $N=0$ each bulk cubic has just one potential so no closed edge is left. Dividing the action by $t$ gives the gauge cubics, the two transports and
$$
        \frac{1}{2t}\int b_{ab}\bar X^a\bar X^b\,\Omega
       -\frac13\int \bar X^a\operatorname{tr}
                   (J\bar X\,\partial_a J\bar X)\,\Omega .
$$
Here $\Omega$ is the fivefold volume and $J\bar X$ the Jacobian. The second coefficient is the sum of the two wall values.

At $N=1$ a one-loop transfer has only the initial cubics, so $c+r$ equals the number of bulk vertices. There is no real time differential. The complex form would have to fill every time direction, impossible by common dilation. On a tree there is just one order-one bulk vertex and no new wall vertex. The term $\lambda Y\wedge c_4$ gives the corresponding single vertex on $dx\,C$. For $Y\wedge F\wedge F/6$ there are two closed edges, both coming from that vertex. A bulk leaf has external $dx\,C$ and constant vector profile, and vanishes by the zero mean of the real homotopy. Thus the two leaves are wall vertices. Write $L_i$ for the gauge curvature current shifted by minus half the tangent trace on wall $i$, as in the [interval calculation](../../../walls/slab.md#endpoint-action). The tree gives the interpolation $(1-x)L_1-xL_2$ after factoring out $t$. Including $\lambda=-t^2/6$, the whole transferred quintic is
$$
 \begin{aligned}
 \frac{t}{2}\int C\wedge
       \left[\int_0^1 ((1-x)L_1-xL_2)^2 dx-\frac13 c_4\right]
 &=\frac{t}{6}\int C\wedge
                 \left[L_1^2-L_1L_2+L_2^2-c_4\right].
 \end{aligned}                                                     \tag{2}
$$
The internal integral in the first expression is the ordinary polynomial moment of the interval coordinate. Exterior products are understood. This recovers the two independent [primary coefficients](../../../walls/slab.md#disk-and-loop-units), with no other quintic.

## Deleting the first odd pure-vector term

Use a joint bulk and lower-wall solution through determinant order three obtained by restriction of the [higher wall construction](../../wall/full-eight.md). Carry out the [changes through power five](../../wall/branch.md#the-first-six-powers) on the bulk projection. For the joint claim use the full flow on both inputs with generator $(G,0)$, where $G$ is the same bulk generator. Explicitly, for $\mathcal F=(R,H)$ the differential equation for the two inputs is $\mathcal F'(G,0)$. By differentiating $\mathcal F'\mathcal F=0$ in this direction, the derivative of the defect along the flow is linear in the defect. Hence the joint solution is preserved. The bulk part is the original flow. These generators are positive in the vector jets and depend only on field strengths. Their first determinant order is at least two, since the initialized order-one terms already agree. Thus the new wall terms preserve the constant tests by the same insertion argument. The generator has one less vector and one less derivative than its interaction, so its wall output has the required interaction length, derivative count and power of $t$. Positive determinant order gives finite recursion. In using an extension to remove power five one may first work at the higher cutoff and then restrict.

For an interaction of power $m$ the relation is $2n=m+w-1$. Through determinant three the only remaining odd power is $m=7,w=0$. Write $t^7 A_0$ for this pure-vector term. Its equation is $d_0 A_0=0$ for the vector differential $d_0$, since the lower odd powers are gone and interior contacts have even loop number. Delete this term, keeping the transformed wall. The bulk defect is still zero through three. The lower-wall defect at three is now exactly
$$
                        -t^7 A_0 .
$$
In fact the term entered directly by the tangential boundary derivative and has no potential for a star. Higher contacts would increase determinant order. The retained bulk vertices all have odd potential number. By [reflection](transfer.md#reflection), on taking an identical upper-wall input the same defect occurs there with the same sign. This reflection is applied **after** the deletion.

By (1) of [the heat transfer](transfer.md), the resulting ten-dimensional action solves its local equation at $N=0,1,2$. At $N=3$ only trees with one defect and order-zero vertices contribute to its right side. Each order-zero bulk vertex would use its only potential on its own external harmonic slot. Hence $c=0$, and also $o=0$ by the tree rule. There is just the marked vertex. The **entire** order-three defect has ten external vectors,
$$
              \left.R_{10}(U/t)\right|_{N=3}
                                    =-2t^6 A_0 .                 \tag{3}
$$
In this projection a change at $N=3$ can enter only by the linearization of the cubic terms. In particular the vector differential on a pure nine-vector change is $d_0$. For a change containing a two-form, the gravitational shift of that two-form must also be retained. Equation (3) alone does not discard this shift or establish exactness of $A_0$.

[Transfer checks](transfer.py) · [Output](transfer.log)
