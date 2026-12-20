# Computing the two coefficients

## Boundary test

In the [current complex](../../../explore/sugra-11d-qme/collaboration/current_complex/README.md) integrate off the unique potential. The scalar part of a primitive contributes only to the scalar output. Test the vector output at the origin against $dx$. Use planar Hamiltonians $x^3,y^6,x^2f$ with vector components $(-\partial_y,\partial_x)$ acting on the Hamiltonian. The marked transverse function $f$ has zero constant term. The six transverse vector waves have their constant and linear terms deleted. In the transverse frame their momenta and the mark momentum are
$$
 (1,0,0),(0,1,0),(0,0,-1),(0,1,1),(-1,-1,0),(-1,0,-1),
 \qquad p_f=(1,-1,1).
$$

All fields and their first derivatives vanish at the origin. Thus the output actions vanish. Pure planar and transverse fields commute. Bracketing the planar slots gives degrees $(7,2),(3,6),(6,3)$ on the remaining pair. None can pair with a linear test to give an $SL_2$ invariant, since the larger degree exceeds the smaller by more than one.

Only the transverse scalar primitive on five transverse vectors and the mark remains. In the lower-index character convention, its total momentum degree is $14=3\cdot3+5$, with determinant power three. Each vector needs at least two powers. For mark order $1,2,3,4$ the exterior character of divergence-free jets times the symmetric character of the mark has multiplicities $75,51,21,3$, by [boundary.py](boundary.py). Here a degree-$j$ jet has character $\operatorname{Sym}^j V\otimes V^*-\operatorname{Sym}^{j-1}V$ for the three-dimensional lower-index character $V$.

[transverse.cpp](transverse.cpp) constructs that many independent columns modulo $1009$ from three determinants and five pairings, alternating over all $120$ orders of the vectors. For each vector pair evaluate the bracket with momenta $tp_i,p_j$ at $t=0,\ldots,6$. The output momentum is $tp_i+p_j$, the polarization $p_j(u_i)u_j-tp_i(u_j)u_i$. With $k$ powers of that momentum, the total degree in the two inputs is $k+1\le6$. Keep powers $2$ through $k-1$ of $t$. For fusion with the mark use $tp_i+p_f$ and factor $p_f(u_i)$, retaining powers $2$ through $k$. These are exact Lagrange sums multiplied by $6!$. The [sixty nonzero weights](cycles.py) annihilate every one of the $150$ incoming columns over the integers. A single polarization gives a nonzero control.

On the planar profile $(3,6,2)$ the sextic occurs once in the product of the cubic, quadratic and test doublet. With the sextic in position two, form the product of the alternating pairings of positions one, three and four with position two, raised to powers $3,2,1$ respectively. Its negative has first nonzero coefficient $+1$ in the [source ordering](../../../explore/sugra-11d-qme/collaboration/current_complex/mixed_planar_stream.py). The $24$ terms with $i,j,k$ second-coordinate choices in those powers have coefficient $-(-1)^{i+j+k}\binom3i\binom2j$. For $h=i+j+k$ their evaluation relative to the pure fixture is $(-1)^h/\binom6h$ by the sextic alternating pairing. At each $h=0,\ldots,6$ the binomial convolution gives $\binom6h$. Thus the multiplier is $-7$. Restoring the three Hamiltonian Taylor coefficients gives $-7\cdot3!6!2!=-60480$.

## Direct calculation for both primitives

For vector momenta $p_i$ with polarizations $u_i$ and test covector $\eta$, the four-current $j$ obeys
$$
 \eta_a j^a=\det(p_1,p_2,p_3,p_4,\eta)\det\big(p_i(u_j)\big)_{1\le i,j\le4}.
$$
[current.cpp](current.cpp) evaluates the output components by integer minors. It reads two different six-current presentations.

* The [one-potential table](../../../explore/sugra-11d-qme/curvature-coupling/third-order/result.json) has $140$ nonzero coefficients with denominator $520$. Use all $720$ relabelings of each word with its orbit size divided by $720$. The stabilizer sign and cardinality are checked.
* The [Ward table](../../../explore/sugra-11d-qme/curvature-coupling/third-order/constant-forms/ward.json) has $67$ selected words, $63$ nonzero coefficients and denominator $60$. Regenerate the specified serial numbers from seed $6365$. Keep label six fixed with momentum minus the total of the other labels. Use full alternation, including stabilizer multiplicity.

For either six-current $P$, $dP-j\circ j$ is a seven-vector current of total momentum degree $16$. The divergence is a six-vector scalar of degree $16$. All slots start at order two. For $dP$ this follows from translation and special-linear equivariance on inserting constant and linear fields. For $j\circ j$ the pairing and volume minors each supply one power per external argument. For divergence the derivative cannot lower any order.

The [character calculation](weights.py) uses all partitions of $16$ with each part at least two, exterior powers of the five-dimensional vector-jet characters, and one additional lower-index test for the current. The determinant power is two in both cases. The lowest exponent after centering and multiplying by the Weyl factors is at least $-4-7-2>-19$.

|Output|Dimension|Fresh transverse tests|Alternating columns|Rank modulo $1009$|
|---|---:|---:|---:|---:|
|Seven-vector current|358|102|840|358|
|Six-vector scalar|74|96|188|74|

[injectivity.hpp](injectivity.hpp) generates two determinants and one pairing per vector, with the output test in the second determinant for currents. All momenta occur at least twice. Full rank proves injectivity over characteristic zero. On these same tests the integer numerators give $dP=j\circ j$, $\operatorname{div}P=0$ for **both** presentations. Thus the two identities hold on the polynomial spaces.

Take planar momenta $s\,dx,t\,dy,a\,dx$, with the fixed transverse mark added to the third. The diagonal weights require three $dx$ and five $dy$ momentum factors. The first slot has order at least two. At $s=t=1$ the difference between $a=1$ and $a=0$ extracts $s^2t^5a$. The pure planar marked linear term vanishes. On each polarization insert the chosen arguments first with their permutation sign, in $\binom94$ and $\binom96$ placements. Both presentations give
$$
 \langle P\circ j\rangle_{\rm wave}=-128,\qquad
 \langle j\circ P\rangle_{\rm wave}=928/5 .
$$
The [canonical bracket sign](../../../explore/sugra-11d-qme/curvature-coupling/third-order/README.md#signs-and-dependence-on-the-second-order-primitive) occurs twice. The primitive equation supplies the minus. Hence the Ward solution gives directly
$$
 \langle\{J,K\}\rangle=(-60480)\big[-(-128+928/5)\big]=3483648 .
$$
The current computation does not require an independence theorem for the choice of $K$. Closure of the full bracket still uses the higher-form Ward equations.

## Heat and angular orientation

The [ordered heat coefficient](../../foundations/bv/heat/README.md) at $H=5$ and two loops is $(-1)^{\binom52}/(2^6\pi^{11/2})^2=1/(4096\pi^{11})$. With zero-based heat edge $j$, crossing the odd contractions gives $(-1)^{78-j}$, canceled by the cut sign $(-1)^j$. The vertex permutations cancel $1/12!$. Fixing the simultaneous translation coordinate has Jacobian one. Counting roots would multiply the result by twelve.

For the [three paths](../../../explore/sugra-11d-qme/VERIFY.md) use cycles $A-B,B-C$, conductances $w_A=1-w_B-w_C,w_B,w_C$ and path resistances $S_P=1/w_P$. Then
$$
 M=\begin{pmatrix}S_A+S_B&-S_B\\-S_B&S_B+S_C\end{pmatrix},
 \qquad U=\det M=S_AS_BS_C .
$$
In the $12$ entry of $dM\,M^{-1}\wedge dM$ the coefficient of $dw_B\wedge dw_C$ is
$$
 -\frac{S_AS_BS_C}{U}\big(S_C(S_A+S_B)+S_AS_B\big)=-U .
$$
The real Pfaffian therefore gives $U/2$. Use $t^P_j=x^P_j/w_P$ with the first fraction dependent on each path. Order the independent $x$ coordinates by path, then $w_B,w_C$. The radial Jacobian with $t$ as first column is
$$
 (-1)^{n_B-1}\prod_{P=A,B,C}w_P^{-n_P-1}.
$$
Indeed the three path sums give the determinant of $S,\partial_{w_B}S,\partial_{w_C}S$, equal to $U^2$. Moving their leading columns into path order crosses the first block twice and the second once.

The other ten columns use the prefix momenta divided by the corresponding $w_P$. Successive differences have unit determinant. Grouping the cycle rows has parity $\binom52=10$. Negating the second group of five rows and negating the $n_B-1$ middle columns gives the lifts $(p,0),(p,p),(0,p)$ of $D_\theta$. The sign $(-1)^{n_B}$ times the radial sign is always negative. Including $U^{-11/2}$ gives
$$
 -\frac{D_\theta}{2}\prod_{P=A,B,C} w_P^{11/2-n_P}.
$$
[heat.py](heat.py) tests the two determinants and the Pfaffian at fifteen positive rational points.

## Arithmetic of the five integrals

The six transverse columns force the four remaining columns to fill both copies of the plane, contributing $st^2a$ since only $-t\,dy$ survives from the one-form. In the remaining Wick tensors set $s=t=1,a=0$. Omitting the linear transverse subtractions uses [horizontality of the complete sum](../../../explore/sugra-11d-qme/collaboration/current_complex/mixed_integration/README.md#the-complete-five-shape-sum-on-one-linear-vector-field). Its shifted Dirichlet factors are path independent and the three inserted columns add to $(q,0)-(q,q)+(0,q)=0$. Only the sum of the reduced shapes computes the projected class.

[ledger.py](ledger.py) computes the ten-column determinants and all support keys and sums every [saved modular partition](../../../explore/sugra-11d-qme/collaboration/current_complex/mixed_integration/six_conserving_shapes/). The individual Wick integrals are inputs. The positive scalar factor after removing $\pi$ is
$$
 \frac{1}{2\Gamma(13/2)}
 \prod_{P=A,B,C}\frac{\Gamma(13/2-n_P)}{(n_P-1)!}.
$$
The remaining divisor two is path reversal. It cancels in a common denominator bound because the reversal acts freely on the complete labelled orders after equal-path identifications.

Use the [degree bounds](../../../explore/sugra-11d-qme/collaboration/current_complex/README.md#sharp-current-and-conductance-degrees-for-all-five-order-g-theta-shapes) of eight jointly and seven on collinear currents. In $\ell_Q$ the coefficient of $\hat m_P$ is $w_Q-\delta_{QP}$. For $Q=P$ write this as minus the other two weights. Thus at degree $k\le7$, the powers $d_P,e_P$ of the means and weights each total $k$, with $d_P+e_P\le k$.

At degree eight the collinear restriction vanishes. Its integral polynomial belongs to the two-row minor ideal over the integers. Indeed monomials mapping to the same collinear monomial differ by swaps between rows, each difference a multiple of a minor. Under the mean substitution each minor contributes two distinct mean labels and the third weight with sign, since for distinct $P,Q,R$
$$
 (w_B-\delta_{BP})(w_C-\delta_{CQ})-(w_B-\delta_{BQ})(w_C-\delta_{CP})=\pm w_R .
$$
Hence the powers now total eight and seven respectively, with $d_P+e_P\le7$.

The normalized simplex moment at powers $k_j$ on noninitial gaps of a path of length $n$, total $d$, is $(n-1)!\prod_j k_j!/(n-1+d)!$. Use the gcd of those factorial products for fixed $d$. The conductance moment is
$$
 \frac{\prod_{P=A,B,C}\prod_{i=0}^{e_P-1}(13-2n_P+2i)}
 {\prod_{i=0}^{e_A+e_B+e_C-1}(13+2i)} .
$$
Include the scalar factor and $60480$ before taking the least common multiple. For the numerator use the [positive-resistance bound](../../../explore/sugra-11d-qme/collaboration/current_complex/mixed_integration/README.md#positive-resistance-bound-for-the-complete-current-coefficients) with the maximum subset-sum norm $R$, endpoint factor $2(8+\sqrt{48})R^3$, nine ordinary spectral norms and unit one-form wedge norm. Every radical is bounded above by its dyadic ceiling with denominator $2^{18}$. The smallest ratio of the modulus to twice the resulting numerator bound exceeds three.

|Shape|Keys|Denominator divides|Coefficient after removing $\pi$|
|---|---:|---:|---:|
|166|28|12143391099840000|$3568529267/12168702$|
|256|280|4047797033280000|$390374345071/1338557220$|
|346|560|2023898516640000|$130687286941/514829700$|
|355|524|4047797033280000|$1673839750871/20078358300$|
|445|768|2023898516640000|$344930551643/4015671660$|

Symmetric Chinese remainder reconstruction gives the sum $1008$. Hence
$$
 \langle\mathcal O_g\rangle=-\frac{1008g}{4096\pi^{10}},
 \qquad
 -\frac{\langle\mathcal O_g\rangle}{\langle\{J,K\}\rangle}
 =\frac{g}{14155776\pi^{10}} .
$$

## Counterexamples to stronger statements

Under the two tested [bosonic matching assumptions](../../../explore/sugra-11d-qme/curvature-coupling/walker/calibration.md), let $\sigma$ denote the exponential phase. Then
$$
 \frac{\lambda^3}{g\hbar^2}
 =-\frac{\sigma^2}{1024\cdot24^3\pi^{10}}.
$$
In units $g\hbar^2/\pi^{10}$ the residual is zero at $\sigma^2=-1$, $-63/128$ at $\sigma^2=1$, and $-693/256$ if the rooted graph is used at $\sigma^2=-1$.

For a cochain test use the [nine-form restriction, equation (2)](../../../explore/sugra-11d-qme/curvature-coupling/third-order/constant-forms/planar-nine/README.md). Replace its third and fourth momenta by $(1,4,0,0,0)$ and $(-2,-5,-3,-3,0)$. Keep the first transverse family. All momenta lie in a four-space, so every graph determinant has rank at most eight. The restriction gives $t=(-1,-4,1,0)$, $R=6720$, $W=1$, $U=-8(3!)^2$. Thus
$$
 \mathcal O_g=0,\qquad
 \{J,K\}=-\frac3{80}\,6720\,(-288)g^4=72576g^4 .
$$
This uses the supplied sewing coefficient. The calibrated identity holds in cohomology.
