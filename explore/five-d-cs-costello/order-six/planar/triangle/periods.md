# The three grounded triangle integrals

The [grouped monomials](polys.jsonl) already include the simplex
weights for coincident edges. In each row the five vertices are
$0,3,4,5,6$. Write $U$ for the determinant of the weighted graph
Laplacian grounded at zero. Thus its degree-four monomials are the
products **on** spanning trees. At $q=11/2$ the individual integral is
$$
 I(\alpha)=\int_{\sum_e t_e=1,\ t_e>0}
     \frac{\prod_e t_e^{\alpha_e-1}}{U(t)^q}\prod_{e\ne e_*}dt_e
 \quad\text{with}\quad \sum_e\alpha_e=22,
$$
eliminating any one coordinate $t_{e_*}$. The [code](periods.py)
uses strict positive integer powers and checks for every proper
vertex subset $S$ of size at least two that the internal edges have
total power below $q(|S|-1)$. These suffice for convergence. Indeed
the vanishing variables in a proper coordinate face contribute to
the order of $U$ by four minus the forest rank of the complementary
edge set. The required strict inequality on the complement follows
by summing the tests on its connected components, or directly by
positivity of the omitted powers when the complement is connected
and spans all vertices.

In file order, the [integrated sums](periods.json) are

| Missing pairs | Terms | Coefficient of $\pi^2$ | Coefficient of $\pi^4$ |
|---|---:|---:|---:|
| $45$ | 807 | $-18379/907200$ | $95717/46448640$ |
| $36$ | 987 | $1033891/13608000$ | $-119093/15482880$ |
| $36,46$ | 470 | $47/302400$ | $1/430080$ |
| Total | 2,264 | $760321/13608000$ | $-130727/23224320$ |

## Two independent vertices

Choose a nonadjacent pair, leaving three anchors. Fix two anchors
at zero and a unit vector. With the other three vertices integrated
in measure $d^{11}x/\pi^q$, one has
$$
 I(\alpha)=\frac{\prod_e\Gamma(\alpha_e)}{\Gamma(q)}
   \int\prod_e |x_i-x_j|^{-2\alpha_e}\!
      \prod_{\rm free}\frac{d^{11}x}{\pi^q}.
$$
To check the normalization, expand the distance powers with their
Schwinger parameters and set the common scale to $\rho$. If $D$ is
the minor deleting both fixed anchors, the Gaussian integral is
$\rho^{-3q}D^{-q}\exp(-\rho U/D)$ by the Schur complement. The
remaining integral against $\rho^{4q-1}d\rho$ gives
$\Gamma(q)U^{-q}$.

The two nonadjacent vertices integrate separately with their incident
gamma factors. For three legs the [odd-dimensional three-point
formula](../../../../circuit-general/three-point-periods/README.md)
gives $\pi^{3/2}$ times a rational Laurent polynomial in the triangle
lengths and perimeter. For two legs of powers $a,b$ the usual
Gaussian beta integral gives
$$
 \frac{\Gamma(q-a)\Gamma(q-b)\Gamma(a+b-q)}{\Gamma(2q-a-b)}
     r^{-2(a+b-q)}
$$
where $r$ is the distance between the two neighbours. This also gives
$\pi^{3/2}$ times rational coefficients. The vertex power sum exceeds
$q$ by the four-point complement test.

Write $s,t$ for the other two anchor distances, with the first side
fixed at one. Put $w=2/(1+s+t)$, $u=sw$, $v=tw$ and $h=q-3/2=4$.
Then $u+v+w=2$ and all three are in the open unit interval. The
remaining measure for a monomial $s^a t^b(1+s+t)^c$, including the
overall $1/\Gamma(q)$, gives
$$
 \frac{2^{c+2+2h}}{\sqrt\pi\Gamma(q)\Gamma(q-1/2)}
 \int u^{a+1}v^{b+1}w^{-a-b-c-5-4h}
              ((1-u)(1-v)(1-w))^h\,du\,dv.
$$
This uses $ds\,dt=2w^{-3}du\,dv$ and the squared doubled area
$4(1-u)(1-v)(1-w)/w^4$. The prefactor removes one $\pi$ from
the two integrated vertices. The existing [terminal
moments](../../../../circuit-general/cores/odd_three_point.py)
evaluate the integral in $\mathbb Q+\pi^2\mathbb Q$ by a common
symmetric cutoff, so any endpoint cancellations take place within
the same integral. The final basis is $\pi^2,\pi^4$.

## Separate checks

* Complete the five positions by attaching a sixth at infinity with
  powers $2q-\sum_{e\ni i}\alpha_e$ to each old vertex. This makes
  every incident sum $2q$ by the total degree. Exchange each of the
  three anchors with infinity in turn, using translation and inversion.
  Indeed inversion contributes a Jacobian $|x|^{-4q}$ and the
  transformed distances supply exactly the new incident powers.
  Take the chosen anchor at zero and another at unit distance before
  inverting. Retain the **original** gamma numerator, dividing only by
  the gamma factors already included in the new independent vertices.
  Some direct powers are negative and are kept as polynomial factors.
  All 6,792 exchanges give the same two rational coefficients.
* For the final 470 terms eliminate vertex 6 directly in Schwinger
  space. Its parameters $x,y$ have powers $a,b$ and the direct
  edge between its neighbours has parameter $z$ of power $c$.
  The determinant factors as $(x+y)$ times the four-point
  determinant with $z$ replaced by $z+xy/(x+y)$. Integrate first
  the ratio $x/(x+y)$, then the share of $xy/(x+y)$ in the new
  length. The resulting multiplier and new index are
  $$
  \mathrm B(q-a,q-b)\,\mathrm B(c,a+b-q),\qquad c+a+b-q .
  $$
  The multiplier is $\pi$ times a rational number. Exchanging each
  edge with its opposite interchanges trees and complementary trees
  on the tetrahedron. The [momentum cut](../../k4/period.md) then
  gives precisely the same 470 periods by a different integration.
* Positive lower endpoints for every individual $I(\alpha)/\pi^2$
  use the 42- and 43-term alternating bounds on
  $4(\arctan(1/2)+\arctan(1/3))=\pi$, squared.

~~~sh
python3 -B periods.py | cmp - periods.json
~~~
