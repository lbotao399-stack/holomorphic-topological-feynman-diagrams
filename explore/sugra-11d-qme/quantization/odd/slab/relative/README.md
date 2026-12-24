# The high relative derivatives of the quadratic term

Consider any $d_0$-closed coefficient at determinant four with eight positive vector slots and two even closed two-forms. Modulo a $d_0$ boundary it admits a representative with **strict vector orders at least two and relative degree at most one** in the two potential momenta. In particular this applies to the [fourth interval test](../four.md) after removing $A_0$. The calculation does not use the source of that test. Allowing the additional $d_2$ variation of a $d_0$-closed pure-vector generator removes the remaining term.

## Relative symbols

Take strict vector waves of momenta $q_i$ and polarizations $v_i$ with $q_i(v_i)=0$. Put $Q=\sum_{i\in\text{vector slots}}q_i$. Write the two form waves as $p_+\wedge u,p_-\wedge v$ with
$$
                        p_\pm=-Q/2\pm k .
$$
The [integrated gradient test](../../../wall/current.md#integration-and-gradient-shifts) applies since $5(4+h)>5+5h$ for $h$ vector slots. Eliminating the sum of the two form momenta leaves independent $q_i$ and $k$. Use the increasing filtration by degree $d$ in $k$. Its leading symbol $f(k;u,v)$ is homogeneous of degree $d$, bilinear in the potentials and satisfies
$$
 f(k;k,v)=f(k;u,k)=0,\qquad f(k;u,v)=(-1)^d f(k;v,u).
$$
It vanishes at $d=0$. For even $d\ge2$ its Schur type is $(d,2)$, and for odd $d\ge1$ it is $(d,1,1)$. Indeed, inside $H_d\otimes H_2$ or $H_d\otimes\Lambda^2$, where $H_d$ denotes a symmetric power of covector labels, symmetrizing one potential with all $d$ momentum slots removes precisely the other Pieri summands. On the totally symmetric summand this follows by polarization. On the $(d+1,1)$ summand test the polynomial $[k,u]\ell(k)^{d-1}\ell(v)\pm[k,v]\ell(k)^{d-1}\ell(u)$ with $[k,u]=(\ell\wedge m)(k,u)$ for independent linear functions $\ell,m$.

For $d\ge2$ every such symbol lifts to an actual integrated coefficient. In a highest-weight polynomial of even type replace $[k,u][k,v]$ by $[p_+,u][-p_-,v]$. For odd type use an alternating trilinear function $[\cdot,\cdot,\cdot]$ and replace
$$
 [k,u,v]\ell(k)\quad\longmapsto\quad
 [p_+,u,v]\ell(-p_-)-[p_+,u,-p_-]\ell(v).
$$
Multiply by the remaining $\ell(k)^{d-2}$, average over the two forms and take linear combinations. These transformations preserve the leading symbol and supply both gradient identities. Equivariant lifts follow by semisimplicity at fixed degree. At $d=1$ the displayed type need only be an upper bound for the space of symbols.

Write $a_i+1$ for the derivative order of vector $i$, with $a_i\ge1$. Each contraction uses $h$ vector pairings and four determinants. Thus
$$
 \sum_{i\in\text{vector slots}} a_i=18-d,\qquad d\le h+4,\qquad d\le18-h .
$$
The first bound uses at most one $k$ per determinant. In particular $d\le11$. The [character calculation](dimensions.py) takes exterior powers on equal-order vectors of character $H_{a+1}H_1^*-H_a$. For even $d$ the potential character is $H_dH_2-H_{d+1}H_1$. For odd $d$ it is $H_d\Lambda^2-H_{d+1}H_1+H_{d+2}$. The [Weyl grid](../../type-i/comparison.md#finite-rank-witnesses) of order nineteen is exact through $h=10$. The least exponent after the Weyl factor is at least $-10-4>4-19$. Total exponent twenty then excludes every collision with determinant power four.

## Vector bracket and the first drop in degree

Number the vectors from zero. Write $B$ for the vector bracket substitution on untruncated wave polynomials and $b$ for its projection to orders at least two on every vector. The pair $i<j$ gives the first vector of momentum $q_i+q_j$, polarization
$$
               q_j(v_i)v_j-q_i(v_j)v_i
$$
and sign $(-1)^{i+j}$. Restore nondecreasing vector orders with the sign of the permutation. For transport of the first form by vector $i$, delete that vector, replace $k$ by $k+q_i/2$ and replace $u$ by
$$
               p_+(v_i)u+u(v_i)q_i .
$$
For the second form use $k-q_i/2$ and $p_-(v_i)v+v(v_i)q_i$. Both signs are $\epsilon_i=(-1)^{i+1}$. The potential formula differs from the contraction of the two-form by a multiple of the new momentum. The terms of degree $d+1$ in $k$ cancel. At degree $d$ the form terms have vector order at most one in $i$, so the strict differential is just $b$. The common transport and the traceless linear action cancel the vector orders zero and one in the full differential.

For odd $d\ge3$ choose the degree $d-1$ part of the lift to be
$$
 g_f(k;u,v)=
 \frac{\partial_u f(k;Q,v)-\partial_v f(k;u,Q)}{2(d-1)} ,
 \qquad \partial_u=u\cdot\partial_k .
$$
In these derivatives hold the potentials fixed. Homogeneity and transversality give
$g_f(k;k,v)=f(k;Q,v)/2$ and $g_f(k;u,k)=-f(k;u,Q)/2$, as required. The difference from any lift at this degree is transverse and can be adjusted by the even lifting formula. On equal potentials $y$ one has $g_f(k;y,y)=\partial_y f(k;Q,y)/(d-1)$.

The degree $d-1$ part of the differential of this lift, after subtracting $g_{bf}$, equals
$$
 \sum_{i\in\text{vector slots}}
 \frac{\epsilon_i}{d-1}
 \left(
 (d-2)y(v_i)\partial_{q_i}f(k;q_i,y)
 -k(v_i)\partial_y\partial_{q_i}f(k;q_i,y)
 \right).                                                     \tag{1}
$$
In a summand $f$ omits slot $i$. To check (1), the two form transports on $f$ give $\epsilon_i y(v_i)\partial_{q_i} f(k;q_i,y)$ by antisymmetry. Transport on $g_f$ has no strict contribution at this degree. The vector bracket on $g_f$ is $\partial_y(Bf)(k;Q,y)/(d-1)$ since the bracket conserves total momentum. The part from $bf$ gives $g_{bf}$. In the rest of $Bf$ exactly one slot has order below two. Indeed a fused vector plus its bracket carries at least three momenta. Only its order-one term can become strict upon multiplication by $Q$, and then the potential inserted must be $q_i$. By cancellation with the linear action this gives, before differentiating and dividing,
$$
 -\epsilon_i\big(
 k(v_i)\partial_{q_i}f(k;q_i,y)
 +q_i(v_i)f(k;q_i,y)+y(v_i)f(k;q_i,q_i)
 \big).
$$
The last two terms vanish. Differentiating the first term gives the two corrections in (1). Equal potentials determine the entire even symbol.

## Ranks

For $h\le3$ every dimension is zero. At $h=5$ the leading bracket tests give the following bounds. The first column of dimensions at $d=1$ uses the larger unconstrained three-index alternating symbol. Injectivity on that whole space suffices.

| $d$ | Dimension at $h=5$ | Incoming | Outgoing |
|---:|---:|---:|---:|
| 1 | 91 | 0 | 91 |
| 2 | 399 | 0 | 399 |
| 3 | 1011 | 0 | 1011 |
| 4 | 2629 | 33 | 2596 |
| 5 | 1691 | 27 | 1664 |
| 6 | 1045 | 20 | 1025 |
| 7 | 186 | 3 | 183 |
| 8 | 22 | 0 | 22 |
| 9 | 1 | 0 | 1 |

Thus the strict $h=5$ cohomology vanishes by descending in $d$. For positive vectors use the [translation comparison](../../../wall/branch.md#translation-comparison-at-fixed-count) both absolutely and relatively to $\mathfrak{sl}_5$. In the latter case the strict truncation uses the stronger inequality above. The positive degrees of $H^*(\mathfrak{sl}_5)$ up to eight are $3,5,7,8$, leaving strict $h=5,3,1,0$ in the linear-field spectral sequence. These entries vanish, hence every positive class at $h=8$ has a strict representative.

At $h=8$ there is no term above $d=10$. For $d=10$ the incoming rank is six on dimension six. After removing that term the two next rows have the following data.

| $d$ | Dimension at $h=8$ | Incoming | Outgoing |
|---:|---:|---:|---:|
| 9 | 191 | 104 | 85 |
| 8 | 4547 | 1811 | 2736 |
| 9 and 8 together | 4738 | $104+1811$ | 2823 |

The joint incoming bound follows by triangularity. For the outgoing rank include (1) from nine to eight. It adds two ranks beyond the diagonal bound. Since the differential squares to zero,
$$
                      4738-104-1811-2823=0 .
$$
Lift a primitive from this two-degree quotient and subtract its full differential. The remaining representative has $d\le7$. The [degree-seven calculation](seven/) then gives $36833-12174-24659=0$. Lift the additional primitive by the same transverse formula and subtract its full differential, leaving $d\le6$. At [degree six](six/) the full bracket ranks give $292135-80918-211217=0$. Repeat the same lifting and subtraction to leave $d\le5$.

At [degree five](five/#one-pairing-and-the-full-primitive) the joint map out of the first two pairing counts gains $80468-80463=5$ over the separate bounds. Together with exactness of the three higher counts this gives a primitive for the full symbol. At [degree four](four/#the-coupled-bracket) the bracket is exact at eight slots since $2602780=493363+2109417$. In descending order lift each primitive by [formula (1)](four/lift.md), subtract the entire differential and take the next symbol of the changed coefficient. The lift denominators at five and four are $28,20$. Formula (3) retains all transport terms. Thus the resulting representative has $d\le3$.

Apply this to the [changed coefficient](../../retained.md#the-first-physical-equation) $A'_2$. Write $Z_2$ for the sum of the lifts including the reduction to the strict complex. Use the full generator $-t^7 Z_2$. Denoting its outputs by double primes gives
$$
 A''_0=0,\quad A''_2=A'_2-d_0Z_2,\quad A''_4=A_4-d_2Z_2,\quad
 Y''=Y'+\frac{6}{2^{32}\pi^{20}}
            \left(\{A',Z_2\}-\tfrac12\{QZ_2,Z_2\}\right).
$$
The new term in $Y''$ starts at three field strengths. Thus $Y''_1=Y'_1$ and the second residual is exactly $3\{A''_2,A''_2\}/(2^{32}\pi^{20})$ after including $d_0Y''_3+d_2Y'_1$. Only the relative momentum degree of $A''_2$ has been bounded.

At [degree three](three/) the last primary subcomplex and the two-pairing quotient are exact at eight slots. The six-active tests supply $4136$ outgoing ranks invisible on the five-active rows. The joint one-direction constraint at two pairings adds $3534-3526=8$. At one pairing the [last extension](three/low/#two-slots-in-the-same-direction-at-one-pairing) adds $53$ pivots and exhausts the primary quotient. The [crossing with zero pairings](three/low/#from-zero-pairings-to-one) contributes one more to the joint test, giving $2295837=380172+1915665$. The [lift at degree three](three/#one-primitive-and-its-lower-terms) has denominator ten. Subtract its full differential and update the total $Z_2$, including the induced term with four alternating form indices. This gives $d\le2$.

At [degree two](two/), restricting the polarizations to the common three-plane gives $155542$ coordinates at eight slots. The tests with at most two nonzero third components miss $16$ of these. Their outgoing bracket is injective by the [alternating determinant](two/#outgoing-bracket). The [joint computation](two/planes/) now gives $155542-32166-123376=0$ on the entire three-plane, including these sixteen coordinates. The primitive there lifts by the same combination of unrestricted polynomials. Add its lift with denominator six to $Z_2$ and apply the displayed change to $A_2,A_4,Y$. The degree-two representative vanishes for all polarizations in the common three-plane. On the [complementary polarizations](two/normal/) the two joint outgoing calculations supply the missing $34+2$ directions. The full strict bracket is exact since $2972197=359727+2612470$. Add the remaining lift with denominator six to $Z_2$. All terms of (3) in the transport calculation vanish at this degree, so the changed coefficient has relative degree at most one.

At [degree one](marked/) the coefficient pairs with the divergence-free vector $Y$ defined by $\iota_Y\Omega=F\wedge F/2$ for the volume $\Omega$. The [two-term translation lift](marked/connecting.md) produces a scalar $S$ on nine strict vector slots. Use the closed pure-vector generator $Z=-S/2$ before solving for the primitive with two field strengths. The [joint bracket, gradient and integration calculation](marked/bracket/) gives
$$
                 662943-101877-561066=0 .
$$
This removes the last symbol of the changed coefficient. Apply the [simultaneous change](marked/connecting.md#return-to-the-physical-coefficient) to the updated interaction. In this step the correction to the power-fourteen primitive can start at one field strength.

## Simultaneous primitive

Let $Z_0$ be the [first pure-vector primitive](../../retained.md#the-first-physical-equation) plus the closed change $-S/2$ above. Let $Z_2$ include the positive-to-strict change, the higher relative lifts and the marked primitive. With $A$ denoting the original power-seven interaction the construction gives
$$
           d_0Z_0=A_0,\qquad d_2Z_0+d_0Z_2=A_2.
$$
Indeed the change by $-S/2$ does not affect $A_0$ and its $d_2$ variation is included before taking the final two-form-count primitive. The power-seven change is linear in the generators at this power. One can therefore use a single flow generated by $-t^7(Z_0+Z_2)$ on the original interaction, using the [integrated change at power fourteen](../../through-seven.md#the-physical-equations). This uses the quadratic term of the flow for the sum of the generators. It does not identify the power-fourteen coefficients of different paths of flows.

## Ward tests at fixed momenta

The linear Ward equations alone at generic balanced momenta do not determine the two-form-count coefficient from its pure-vector part at nine or ten inputs. Use the [single-slot operators](../../../../curvature-coupling/third-order/constant-forms/endpoint.md#operators) at unit coupling. In a covector basis $e^1,\ldots,e^5$ take $W=\langle e^1,e^2,e^3\rangle$ and $h_i=(p_i\wedge e^1\wedge e^2\wedge e^3)^\sharp$. The product of form functionals $\alpha_i(h_i)$ is killed by the three operators with two-forms in $\Lambda^2 W$. Apply the other seven basis operators in lexicographic product order. This gives a singlet at nine inputs. At ten inputs append to that product one further odd operator acting with two-forms
$$
           f_8=p_9\wedge e^1,\qquad f_9=p_8\wedge e^1
$$
at slots eight and nine, now numbered from one, with all others zero. It anticommutes with the total Ward operators since $p_8\wedge f_8+p_9\wedge f_9=0$. Thus both products give singlets. They retain at least two forms since each operator can change only one slot.

For the first $n-2$ slots test on vectors $u_i$. The coefficient with two forms is the determinant of the operator entries $f(h_i,u_i)$ times $\alpha_{n-1}(h_{n-1})\alpha_n(h_n)$, since each change must hit a different vector position. The [integer test](minor.py) gives determinant one in both cases and values $-4,4$ respectively. Nonvanishing is open in the wave data. These examples concern just the linear identities on waves. They do not impose determinant four, permutation symmetry or nonlinear closure.

## Replay

Run `python3 -IB replay.py` with SymPy, C++20 and Accelerate or CBLAS. The [replay](replay.py) rebuilds the dimensions, evaluates the Ward minors and checks the [rank transcript](verify.log). The [symbols](waves.hpp) contract four determinants and one pairing per vector, alternating equal-order vectors. For odd $d$ alternate one $k,u,v$ triple. For even $d$ alternate two distinct $k$ slots against $u,v$ respectively and specialize to equal potentials. Where a determinant already performs an alternation, its nonzero scalar factor can be omitted.

The [differential](solve.cpp) uses the [root extraction and exact elimination](../../type-i/noncurrent/#rank-witnesses) over $\mathbb F_{17}$. For (1), $f(k+z(q_i\pm y);q_i,y)$ has degree at most eight in $z$ when $d=9$, since its ninth coefficient vanishes by transversality. Half the difference of the two quadratic coefficients gives $\partial_y\partial_{q_i}f$. Eight roots isolate both required orders. The vectorized products use at most fourteen logs bounded by fifteen. Decoded sums are reduced in batches of at most $4095$ terms. Each pivot rank gives a characteristic-zero lower bound by lifting the transverse waves and the indicated contractions. No assumption that the sampled columns span is needed.
