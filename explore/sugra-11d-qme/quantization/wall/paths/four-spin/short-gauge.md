# Two-spinor gauge errors through thirteen skew jets

Let $K_S$ be the [two-spinor evaluation kernel](../clifford.md)
modulo $f=m-l\ge7$, with Clifford grade $2m$ and relative momentum
degree $l$. Write $d_g^S$ for its gauge differential and $q$ for
the number of positive skew gauge jets. Allow arbitrary independent
colourless spectators with zero gauge differential. Work at a point
or after integration. Then
$$
                         H^q(K_S,d_g^S)=0\qquad(q\le13).              \tag{1}
$$
Let $B$ be the [scalar spin contact](../spin-ten/endpoint.md#the-image-at-a-point)
with five skew actions. If $d_g^S\Delta=0$ and $B\Delta=0$ in
this range, **every** kernel primitive $d_g^S U=\Delta$ satisfies
$$
                              BU=0 .                                 \tag{2}
$$
The terms of the same contact with one or more vector actions
vanish on $U$ as well. In particular $B\Delta=0$ holds if only
$m\ge6$ occurs. These statements precede substitution of the
spectators. They require the equations on the independent inputs.

## Gauge calculation

Eliminate the spinor sum momentum by conservation, keeping the
relative momentum. Before integration the gauge complex is a
polynomial extension in the total momentum, by the
[positive Taylor formula](../spin-ten/comparison.md#a-lift-on-all-gauge-orders).
Thus one may use the same calculation with the sum eliminated
or with arbitrary spectator coefficients. Filter by odd $f\le5$.
The graded differential consists of positive splitting and the
first-jet insertion lowering $m,l$ by one.

We include $q=14$ in the support calculation. In the free quotient
$m>8$ the [open paths](../#the-open-paths) after splitting are odd
exterior words. At most five are singletons, so $q\ge3m-10\ge17$.
For $m\le8$ use the [first resolution family](../spin-kernel.md#separating-the-first-family).
The remaining families have effective degree at least seventeen
and contribute nothing in this range. At resolution index $t$
there are $17-m+t$ nonempty paths with transposed endpoint
shape $(17+t,17-2m,1^t)$. If $e$ is the sum of length minus one
on these paths and $q_c$ counts letters on cycles, then
$$
                e+q_c=q-17+m\le m-3.
$$
After splitting, a path with two first heads is an odd word.
At least $m$ paths need two first heads. Only five can be
singletons, so $e\ge2(m-5)$. Hence $3\le m\le7$.

Take the [insertion test](../spin-kernel.md#positive-symbol-orders)
at fixed $t$ before joining. In auxiliary order $1,\tau,2$ the
weights are $(17+t,t+1,16-2m)$. On the dual the differential
removes an ordinary $22$ singleton and multiplies by the
corresponding spin momentum. The two raising filtrations there
apply since $2m-3+t>0$ at every tested position. After the
Koszul contraction there is no $22$ singleton. For $l\ge2$ the
only possible separate odd cohomology requires
$$
                     t=15-2m,\qquad e\ge7+t .
$$
But $e\le4$. At $l=1$ the ordinary two-head string excludes
$m\ge6$ by $2m-1+t>10$. Only $m=4$ remains since $f$ is odd.

To check the degree-one quotient at $m=4$ and the order-zero
terms $m=3,5$, use $x=X_{11},\theta=X_{12},b=B_1,c=B_2$ as in the
[reflected calculation](../spin-nine/#first-family-symbols).
These singleton powers are $a,k,u,v$ respectively, with
$a,k\le5$. For the longer paths let $i_1,i_2,i_\tau$ count
their endpoint labels. At $j=l=0,1$ the relevant weight before
the root shift gives
$$
  2a+k+i_1-v-i_\tau=16,\qquad
  k+v+i_2=16-2(m-j),\qquad
  u=t+1-v-i_\tau .
$$
For $e=0$ the first left side is at most fifteen. For $e=1$
only a $12$ doubleton can contribute, since even words are
skew on the endpoints. It forces $a=k=5,v=0$, making the
second left side six. This excludes the degree-one quotient,
where $m=4,j=1$ requires ten. It excludes $m=3$ as well.

The sole candidate through $q=13$ is $m=5,l=0,q=13$, with
one $12$ doubleton and singleton product $x^5\theta^5 b^{t+1}$.
At order zero use the [quotient by lowerings](../spin-nine/#the-joining-calculation)
after deleting the $22$ singleton. Replace the doubleton by
the $1\tau$ doubleton and apply $\tau\to2$. Its action on $b$
meets the saturated exterior product $\theta^5$. The remaining
term is precisely the candidate, so its class vanishes. This
proves (1) by the finite filtrations at fixed derivative weight.

## Contact

The [formal identity](../spin-contact.md#why-the-identity-is-formal)
gives $d_g BU=-B\Delta=0$. The scalar contact of a kernel
coefficient lies in the pure trace kernel $K$, by reflection.
It has $q-1+5\le17$ active skew letters. The
[determinant resolution](../#width-on-five-derivative-directions)
gives $H^{17}(K,d_g)=0$ and $K^{16}=0$, with all earlier
cochains zero as well. Thus the closed coefficient itself is zero.
This proves (2) at a point. It also holds after integration by
[translation freeness](../#why-integration-costs-no-additional-gauge-degrees)
with spectator coefficients. Each additional vector site removes
one skew action, leaving at most sixteen letters, so these terms
vanish without a closure test.

## The next degree

At $q=14$ the only remaining possibility is $m=5,l=0,e=2$
without cycles. The [excess-two joining test](../spin-kernel.md#the-two-excess-two-cases)
uses exactly these data. Its Pfaffian equation leaves $t=0,1$.
All letters are first jets on this page. Thus cohomology is
supported only at active gauge plus relative spinor derivative
degrees $14,15$, counting no spectator or total momentum.
A cocycle supported on $m\ge7$ has $l\ge2$ and at least
sixteen active derivatives, so it still has a kernel primitive.
In this case $BU$ is a closed pure kernel element at degree
eighteen. It has a unique pure gauge primitive at seventeen,
by the same two consecutive vanishing results. This last
argument does not establish (2) at fourteen.

Run `python3 -IB short-gauge.py | cmp - short-gauge.log` here
for the endpoint and degree tests.
