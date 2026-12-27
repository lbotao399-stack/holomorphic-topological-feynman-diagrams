# The marked four-loop contact reverses the angular shift

Use the [real four-wave coordinates](real-channels.md#all-real-shapes)
$u>v>w\ge0$, the three ordered squares of differences of pair sums,
$P=u+v+w$ and the signed alternating factor $\Delta$. For the
coefficient of $V^2$ in the planar master equation, hold $\rho=w/v$
and the scale $sdP=\sigma_2 P/24$ fixed and vary $R=u/v$.
Write $R_0,R_2$ for the simple zeros of the binary Jacobiator and the
dressed two-loop term, respectively. The [complete marked integral](marked-four.md)
gives, at $sdP=0$,
$$
 \boxed{\begin{aligned}
 74525 &<10^6\,\frac{\partial R_0}{\partial(sdP)}<142483,\\
 2000 &<10^6\,\frac{\partial R_2}{\partial(sdP)}<6000 .
 \end{aligned}}
$$
The second line uses the [rational two-loop test](real-channels.md#turning-on-the-moyal-deformation).
The initial velocity of the binary zero increases strictly with $\rho$.
Both zeros move towards larger $R$ for small positive $sdP$, and
their separation increases. The first velocity exceeds twelve times
the second at every shape, including the limiting ratios.

For comparison, omit just the new soft four-loop term in the scalar
recursion for $u_7=[dV^2]c_7$. The resulting binary zero has initial
velocity strictly between $-105748/10^6$ and $-60357/10^6$, decreasing
with $\rho$. This sign reversal measures the effect of the diagram
sum. The omission does not solve the full Ward identity.

## Response of the contact at fixed scale

Take $K_6,K_7$ as in [the projections](projections.md). Divide the
four-loop term at $V^2$ by $s^6K_6$. Its derivative in $sdP$ at zero is
$$
                  \frac{K_7}{P K_6}.
$$
Cancel $\Delta$ before extending to repeated squares. The derivative is
strictly positive and increases whenever at fixed $P$ a positive
amount is transferred from a smaller square to a larger one with all
squares kept nonnegative. The sharp bounds are
$$
 \left.\frac{K_7}{P K_6}\right|_{(1,1,1)}
 \ \le\ \frac{K_7}{P K_6}\
 \le\ \left.\frac{K_7}{P K_6}\right|_{(1,0,0)} .
$$
After multiplication by $10^9$ the lower endpoint lies in
$(58435304,58435305)$ and the upper in $(241814767,241814768)$.

Indeed put $A=K_6/\Delta$ and $B=K_7/\Delta$. All 15 coefficients
of $A$ and all 21 of $B$ in $u-v,v-w,w$ are strictly negative.
For each of the pairs $(x,y)=(u,v),(u,w),(v,w)$ the polynomial
$$
 \frac{A(\partial_x-\partial_y)B-B(\partial_x-\partial_y)A}{x-y}
$$
is homogeneous of degree seven and has 36 strictly positive coefficients
in the same three differences. This gives the transfer statement by
differentiating $B/(PA)$ at fixed $P$. Equalizing squares gives the
minimum and concentrating them on one entry gives the maximum.
The two extremal triples have $\Delta=0$ and bound ratios on strict
shapes by limits. The signs are uniform on the closed triangle $P=1$.
By [convergence](convergence.md), the normalized four-loop response
itself is therefore strictly increasing under these transfers for
all sufficiently small positive $sdP$. The divided difference of
derivatives extends analytically at equal entries by symmetry.

## Binary zero

In the [Jacobi monomials](projections.md#eliminating-the-unknown-action-coefficients)
put $b_3=[V]c_3$, $b_4=[dV]c_4$, $u_6=[V^2]c_6$. After dividing
by $\Delta$ the two consecutive binary coefficients are
$$
 B_6=\frac{u_6J_{1,13}+b_3^2 j_{7,7}}{\Delta},\qquad
 B_7=\frac{u_7J_{1,15}+u_6J_{3,13}+b_3b_4 J_{7,9}}{\Delta}.
$$
At $(u,v,w)=(R,1,\rho)$ the equation after removing the fourth
power of the common scale starts with $B_6+(sdP)B_7/P$.
The [simple zero](real-channels.md#exact-sign-calculation) has
$\partial_u B_6<0$. With $D=P\partial_u B_6$ the velocity is
$-B_7/D$ there. Omitting the new contact replaces
$B_7$ by $B_7+([\tau^3]K_7)J_{1,15}/(210\Delta)$, with
$[\tau^3]K_7$ given in [equation (2)](marked-four.md#integrated-contact).

To check the velocity along the whole zero curve, first bracket
$$
       \frac{488+526\rho}{100}
       <R_0(\rho,0)<\frac{499+526\rho}{100}.
$$
Substitute $\rho=h/(1+h)$ at each endpoint. Clearing $(1+h)^4$
in $B_6$ gives five positive coefficients at the left and five negative
at the right. Differentiating the velocity along $B_6=0$ gives numerator
$$
 \begin{aligned}
 & B_7\big((\partial_w D)\partial_u B_6-(\partial_u D)\partial_w B_6\big)\\
 &\qquad -D\big((\partial_w B_7)\partial_u B_6-(\partial_u B_7)\partial_w B_6\big)
 \end{aligned}
$$
over $D^2\partial_u B_6<0$. In the bracket set
$100u=526\rho+(488+499l)/(1+l)$ with $h,l\ge0$.
Clearing $(1+h)^{11}(1+l)^{11}$ gives 144 negative coefficients
for the complete numerator and 144 positive ones under the omission.
All sign tests in $\pi^2$ use rational interval evaluation of the
coefficient polynomials by Horner's rule with the
[same two bounds](marked-four.md#the-second-computation-of-the-source).

At $\rho=0,1$ isolate $R_0$ by 55 bisections of $(4,11)$.
For a candidate velocity $k$, test $B_7+kD$ throughout this isolating
interval $(a,b)$ by substituting $u=(a+bl)/(1+l)$ and clearing
$(1+l)^5$. The [six signs per endpoint](marked_angles.py) locate
the velocities as follows.

| $\rho$ | Complete velocity times $10^6$ | With the soft term omitted, times $10^6$ |
|---:|---:|---:|
| $0$ | $(74525,74526)$ | $(-60358,-60357)$ |
| $1$ | $(142482,142483)$ | $(-105748,-105747)$ |

~~~sh
python3 -IB real_channels.py | cmp - real_channels.log
python3 -IB marked_angles.py | cmp - marked_angles.log
~~~
