# The cubic soft coefficient at four loops

Take the [scalar normalization](reduction.md) before $(384Vs^3/\pi)^2$, with all ten vertices classical. Put
$$
 p_0=(-2\tau,-\tau),\qquad p_1=(1,0),\qquad
 p_2=(0,1),\qquad p_3=(2\tau-1,\tau-1).
$$
For the [fifty graphs](../../../../../deepen/o3/higher_orders/four-loop-graphs.json), ordered from zero, the complete $\tau^3$ coefficient belongs to $\mathbb Q\pi^2+\mathbb Q\pi^4$. More precisely, use the two [evaluated bare kernels](../../../../../deepen/o3/higher_orders/four_loop_reduction/four_point.py) at $((1,0),(0,1),(-1,1),(0,-2))$,
$$
 K_0=-\frac{\pi^2}{10500},\qquad
 K_4=\frac{\pi^2}{4536}+\frac{\pi^4}{322560}.
$$
Writing the two rational coordinates of the requested coefficient as $(A,B)$ gives the reduction
$$
 A\pi^2+B\pi^4
 =-10500\left(A-\frac{640}{9}B\right)K_0+322560 B K_4. \tag{1}
$$
The [complete evaluation](soft_distinct.md) fixes both rational coordinates. The three series-parallel contributions are given below, followed by the coefficient formula. The [eight tetrahedral integrals](soft_k4.md) cover graphs 3–10. Reorganizing the rest by [soft insertion](soft_sites.md) accounts for all 200 choices of graph and soft slot.

## Three complete integrals

Use the two-arm [resistance chart](../../../../../deepen/o3/higher_orders/four_loop_sp/) on graphs 0, 1, 2. Each arm has paths of lengths $(1,3)$ or $(2,2)$. The chart uses outer conductance fractions $a,b,1-a-b$, inner shares $u,v$, two inner resistance and right-lead fractions $(x,s),(y,t)$, and two path-tail pairs $(m,n),(M,N)$. Write the share factors as
$$
 f_{13}(u)=u^2,\qquad f_{22}(u)=-u(1-u).
$$
For ordered external momenta $(r_0,r_1,r_2,r_3)$ the signed density with respect to these twelve coordinates is
$$
 \frac{3\epsilon}{4}\,
 \frac{(1-a-b)^{3/2}\sqrt{xy}}{\sqrt{u(1-u)v(1-v)}}\,
 f(u)f(v)(m-n)(M-N)[r_0,r_1]^2 [r_2,r_3]^2 ,
$$
with $\epsilon=-1,+1,+1$ respectively. Each arm uses its own share factor. The two tails are ordered $1>m>n>0$ on $(1,3)$ and range independently over the unit interval on $(2,2)$.

The squared bracket of the soft arm starts at $\tau^2$. The area at the soft vertex starts at $\tau$. Hence all ten currents needed for the areas may be evaluated at $\tau=0$, replacing the soft external momentum by its derivative only in its own vertex. Order the slots temporarily by soft input, its partner, then the two other inputs. Give the three hard slots the momenta $(1,0),(0,1),(-1,-1)$. If $L$ permutes this triple, its determinant is the sign of the permutation. The four powers from the density and ten from the vertices give total determinant power fourteen. Pull back the soft velocity $q=(-2,-1)$ through $L$. Summing the six hard assignments with signs therefore replaces the soft velocity and its squared bracket together by
$$
 \sum_{\substack{L\\\mathrm{hard\ permutations}}}
 (\det L)\,[L^{-1}q,(1,0)]^2 L^{-1}q=(6,12).
$$
Restore the slot permutation and the ordered flag sign.

[The replay](soft_sp.py) multiplies the ten [original vertex areas](../../../../five-d-cs-costello/order-six/series-parallel/calculate.py) and performs each share integration first by the normalized moments $\binom{2i}{i}/4^i$. The remaining moments for powers $(i,j)$ of $(a,b)$, $(x,s)$ and $(m,n)$ are respectively
$$
 \frac{4}{35}\frac{i!j!}{(9/2)_{i+j}},\qquad
 \frac{4}{15}\frac{(3/2)_i j!}{(7/2)_{i+j}},\qquad
 \begin{cases}
  1/((j+1)(i+j+2)) &(1,3),\\
  1/((i+1)(j+1)) &(2,2),
 \end{cases}
$$
where $(c)_j$ is the rising factorial. Use the last two formulas again on the other arm. The two share integrals restore $\pi^2$.

| Graph | Contribution after automorphisms, divided by $\pi^2$ |
|---|---:|
| 0 | $29209559/22614875776128636000000$ |
| 1 | $2905855837/77569023912121221480000000$ |
| 2 | $-960824519/77569023912121221480000000$ |
| Sum | $145076447/110183272602444916875000$ |

The direct thirteen-edge density with the chart Jacobian checks the signs at a rational point on all 72 assignments. The unweighted kernels on graphs 1 and 2 vanish after integration. Both contribute here.

## The remaining polynomial

Use the same flag orientation as in (1) of the [planar reduction](reduction.md). On graph $i$ let $D$ denote the projective density in the thirteen edge times $t$. Write $U$ for its period determinant and $z_v$ for the incoming area at vertex $v$. With $P$ taken before permuting the four labels form the integer polynomial
$$
 N_i(t)=P\,[\tau^3]
 \sum_{\substack{\sigma\in S_4\\\mathrm{hard\ assignments}}}
 \operatorname{sgn}(\sigma)
 \left(4U^{11/2}D(t;p_\sigma)\right)
 \prod_{v\in\Gamma_i} U z_v(t;p_\sigma). \tag{2}
$$
The [bare pole calculation](../../../../../deepen/o3/higher_orders/four_loop_reduction/#four-loop-cubic-graphs-on-nine-schwinger-parameters) applies before splitting. The first factor in parentheses is homogeneous of degree nine in the original times and has degree at most two in each total chain resistance with fractions fixed. Indeed clearing the four holomorphic rows of each coordinate and two inverse matrices in the Pfaffian gives an integral numerator with denominator $t_0 U^7$ after multiplying by $4U^{11/2}$. The projective pivot and pole cancellations divide by primitive integer polynomials, so the quotient is integral.

For each vertex $U z_v$ is homogeneous of degree four and separately affine in the chain resistances. This is the [bordered Kirchhoff determinant](../../../../five-d-cs-costello/order-six/quadratic/#two-insertions-without-a-quartic-interpolation-grid) with two current readouts. In its four upper rows each resistance gives one rank-one update. Its monomials are complements of spanning trees. In particular $N_i$ has degree $9+10\cdot4=49$ and separate degree at most twelve per chain.

For a fixed assignment, every current perturbation is parallel to the soft velocity. Thus $U z_v$ is affine in $\tau$ and the bare factor has degree at most four, choosing coordinates so only four holomorphic rows vary. At zero the split column at the soft vertex vanishes. So does the soft area. Only the linear and quadratic bare coefficients are needed in (2). [The determinant replay](soft_core.py) computes them from $\tau=0,\pm1,\pm2$ and checks the full Pfaffian formula against the [direct kernel](../../../../../code/htk/brute.py) on all fifty graphs. At $t=(1,\ldots,13)$ all fifty alternating quadratic coefficients vanish and all fifty cubic coefficients are nonzero. These point values do not exclude cancellations between integrals.

## The two rational coordinates

For a monomial $t^b$ of (2), each chain $e$ has power
$$
 \alpha_e=\sum_{\substack{j\in e\\\mathrm{segments}}}(b_j+1),
 \qquad 1\le\alpha_e\le15,\qquad
 \sum_{\substack{e\\\mathrm{chains}}}\alpha_e=62 .
$$
The bound uses at most two insertions per chain. With positive projective volume $\Omega$ on the nine total resistances $R_e$ define $a_i(\alpha),b_i(\alpha)$ by
$$
 \int \Omega\, U(R)^{-31/2}
 \prod_{e\,\mathrm{chain}}R_e^{\alpha_e-1}
 =a_i(\alpha)\pi^2+b_i(\alpha)\pi^4.
$$
The monomials of the collected numerator satisfy the strict cyclic inequalities by [absolute convergence and the lowest-degree test](../../../../circuit-general/three-point-periods/). Indeed if a set of segments scales to zero, its nonzero lowest term controls the absolute integral on an open set of ratios. Applying this to unions of chains gives the corresponding scalar test. Each simplex integral on one chain is $\prod_{j\in e} b_j!/(\alpha_e-1)!$. Hence the exact rational pair in (1) is
$$
 \begin{aligned}
 (A,B)={}&\left(\frac{145076447}{110183272602444916875000},0\right)\\
 &+\sum_{\substack{3\le i\le49\\\mathrm{graphs}}}
 \sum_{\substack{b\in\operatorname{supp}N_i\\\mathrm{edge\ monomials}}}
 \frac{[t^b]N_i}{4|\operatorname{Aut}\Gamma_i|}
 \frac{\prod_{j=0}^{12}b_j!}{\prod_{e\,\mathrm{chain}}(\alpha_e-1)!}
 (a_i(\alpha),b_i(\alpha)).
 \end{aligned}\tag{3}
$$

Use the finite [three-point formulas](../../../../circuit-general/three-point-periods/) at $q=31/2$ for all three scalar maps. Edge numbers below start at zero as in the census.

* Graphs 11–38 use the prism with powers in positions $(1,2,5,4,3,8,0,6,7)$.
* Graphs 39–49 use $K_{3,3}$ with positions $(0,1,2,3,5,6,4,7,8)$.
* On graphs 3–10 merge parallel powers $\alpha_7,\alpha_8$ to $m=\alpha_7+\alpha_8-q$. Combining the two leads gives $w=m+\alpha_1+\alpha_5$. The remaining tetrahedron has spoke powers $(\alpha_0,w,\alpha_2)$ and rim powers $(\alpha_3,\alpha_6,\alpha_4)$. Multiply its scalar period by
$$
 \frac{\Gamma(q-\alpha_7)\Gamma(q-\alpha_8)}{\Gamma(2q-\alpha_7-\alpha_8)}
 \frac{\Gamma(m)\Gamma(\alpha_1)\Gamma(\alpha_5)}{\Gamma(w)}.
$$
The factor is rational times $\pi$, and the tetrahedron channels are $\pi$ and $\pi^3$. The three sample maps at the actual pole agree with the [bulk scalar worker](../../../../../code/htk/_bulk_period_worker.py).

## The second channel from three residues

In the three-point formula the final triangle has $u+v+w=2$, $0<u,v,w<1$. Include its integer weight in the Laurent polynomial $f$. For the constant part of the common-cutoff integral,
$$
 [\pi^2]\operatorname{FP}\int f\,du\,dv
 =\frac16\sum_{\substack{(u,v,w)\\\mathrm{cyclic}}}
 [u^{-1}v^{-1}]\, f\big|_{w=2-u-v}. \tag{4}
$$
Here coefficient extraction at a corner treats $2-u-v$ as a unit. For a nonnegative power of $w$, expand it. The only possible double residue is then at $u=v=0$. In the two-side gamma formula the coefficient of $\pi^2$ can occur only for both powers $i,j\le-1$ and $i+j+3\ge1$. This forces $i=j=-1$, giving $1/6$. The argument applies in cyclic order whenever one power is nonnegative. If all three powers are negative, multiply by $(u+v+w)/2=1$ until a power reaches zero on each branch. This proves (4) by linearity. With the exterior $\pi^2$ restored this computes the $\pi^4$ channel of the scalar period. The replay checks the identity against 24 triangle recurrences.

## The second period in the physical bracket

By [the soft equation](projections.md#the-remaining-two-coordinates), the actual multiplier at area power thirteen satisfies
$$
 [V^2]c_6=\frac{1875129833153}{1645998260226445125000}
              -\frac{12288}{13}(A+B\pi^2).
$$
In particular the three series-parallel graphs shift this coefficient by
$-74279140864/59682605992990996640625$. The vanishing of the bare periods of graphs 1 and 2 does not extend to the Poisson response.

At every $k\ge6$ the coefficient $[d^{k-6}V^2]c_k$ belongs to $\mathbb Q+\mathbb Q\pi^2$. Indeed at order $s^{6+h}d^hV^2$ four loops use only the Moyal multiplier, with $2h$ extra area factors. In (3) replace the pole by $31/2+2h$ and total power by $62+8h$. The same [scalar period theorem](../../../../circuit-general/three-point-periods/) applies, with the two-arm integrals still rational times $\pi^2$. The prefactor $384^2/\pi^2$ then gives the indicated space. The two-loop part is rational by the [theta moments](theta.md), since only one vertex carries the first power of $V$. At tree level terms with two such vertices are rational too. The soft recursion now gives the assertion by induction. No multiplication of two coefficients containing $\pi^2$ occurs in this sector.

Since $\pi^2$ is irrational, the coefficient of $\pi^2$ alone in (3) of the [integrated projection](projections.md#eliminating-the-unknown-action-coefficients) gives
$$
 [\pi^2]\left(\left(\frac{384s^3}{\pi}\right)^2\mathcal O_4(F_0)\right)
 =-D\mathcal J(F_0)\big[[\pi^2]F_2\big].
$$
Here $F_j=[V^j]F$ and $[\pi^2]$ selects the second rational coordinate after normalization. Thus this entire period channel is a variation of the classical Jacobi polynomial at the Moyal series. The nonzero projected quantities in (1) and (2) of [that calculation](projections.md) lie entirely in the rational channel.

## Replay

Run with Python, python-flint and SymPy. The first calculation integrates graphs 0–2. The second checks the master values, three monomial maps, residue formula and all fifty polynomial point tests. Use [the tetrahedron replay](soft_k4.py) for graphs 3–10.

~~~sh
python3 -IB soft_sp.py | cmp - soft_sp.log
python3 -IB soft_core.py | cmp - soft_core.log
~~~
