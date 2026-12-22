# Two remaining tests for eight planar momenta

Use the notation and eleven corrections of [the transverse low-vector calculation](low.md). On the same eight planar momenta, require all seven vectors to be tangent, allowing arbitrary low and high components. The remaining equation on this family is equivalent to the two tests below. Their values have not been established to vanish.

1. Take $H_i,H_j,Y_m(y)$ on distinct low positions. At separate balance use $U_a(v),U_b(w),K_c,K_d$ on the four distinct high positions. The high momenta are arbitrary. One low momentum list suffices, with coordinate tests for $y,v,w$ as described below.
2. With the same three low vector types, use three high spanning vectors $(v_j,-l_j(v_j)n_j)$ and one pure high Hamiltonian $K_d$, where $k_j(n_j)=1$. The low list is free subject to balance. Test separate balance and the first derivatives in the shifts.

## First test

The first-plane degree is $12+2r+s=18$ for $r=s=2$, equal to the minimum $16+r$. The response is cubic in the two low Hamiltonian momenta and quadratic in the other six, with no high shift dependence, even for the mixed spanning vectors. At this minimum there is no low balance relation.

Fix $y$ and the high data. Wedge with either row of the first-plane sum on three low Hamiltonians, $Y_m(y)$ and all four high vectors. Removing a high first-plane vector gives a solved three-low-Hamiltonian response. The three remaining coefficients satisfy the vector relation between the low Hamiltonians. Consequently the response equals $\det(H_i,H_j)T_m$. Indeed the quotient by this determinant agrees over all pairs among the seven unmarked low labels by exchange along triples. The minors have no common factor. The quotient is polynomial, quadratic in every low momentum.

Use the simultaneous shear $(v,y')\mapsto(v,y'+Cv)$ as in the second multiplication test of the preceding calculation. Start with three low Hamiltonians at $i,j,m$ and all four high vectors. The response after changing only the high slots is zero, as is the simultaneous transform. Differentiating their difference, with $C$ valued in the line of $y$ and its scalar linear functional arbitrary, gives
$$
 H_i\det(H_j,H_m)T_i+
 H_j\det(H_m,H_i)T_j+
 H_m\det(H_i,H_j)T_m=0 .
$$
Uniqueness of the relation forces $T_i=T_j=T_m$. Thus all eight quadratics occur symmetrically.

The symmetric eighth power of binary quadratics decomposes into $V_{16},V_{12},V_8,V_4,V_0$. Since $v,w$ contribute $V_2\oplus V_0$, only the scalar survives. The full response has the form
$$
 \det(H_i,H_j)\det(v,w)
 \left(\sum_{\substack{P\\\mathrm{pairings\ of\ the\ eight\ low\ slots}}}
 \prod_{\{s,t\}\in P}[x_s,x_t]^2\right)
 L(k,h;y).
$$
The factor $L$ is linear in $y$ and $h$ separately. Take two copies each of $(1,0),(-1,0),(0,1),(0,-1)$, with one positive coordinate direction at each Hamiltonian and any remaining label for $Y_m$. Exactly $4!=24$ pairings survive and the Hamiltonian determinant is one. Choose $v,w$ to be the ordered coordinate basis and evaluate at both coordinate directions of $y$.

## Exhaustion by the two tests

For $r+s=4$ and $r=2$, two pure high Hamiltonian positions are available. Once the first test vanishes, wedge with the second-plane rows to obtain the cases with two and three low $Y$ vectors, just as at $r\ge3$. At $r+s=5$ and $r=2$ there is only one available pure high Hamiltonian. With one low $Y$ this is the second test. With two low $Y$ insert that high Hamiltonian and use the second-plane rows. Removing a spanning vector gives a solved $r+s=4$ term.

The second test involves one excess first-plane power, since $12+2r+s=19$ and $16+r=18$. Before balance it is a sum of a shift-independent polynomial and terms linear in individual shifts. If the separately balanced value is zero, the shift-independent term is a sum of the two low totals times minimum-degree polynomials by the balance resolution. Replace these totals by minus the sums of the corresponding shifts. Thus its remaining values are determined by the first shift derivatives, taking any balancing recoil on a low ordinary position. Minimum degree has no balance relation.

For $r=1$ and then $r=0$ with $r+s=4,5$, insert an additional Hamiltonian at an ordinary low slot and wedge with the first-plane rows. Removing a high spanning vector gives the solved family with one more low Hamiltonian. There are at most two low Hamiltonian replacements, and their directions can be taken independent. This forces each to vanish. For $r+s=6$ the only new possibility has $r=2,s=4$ and one low $Y$. Use the common second-plane direction argument in the preceding calculation, since terms with one fewer spanning vector have just been exhausted. All other counts were already solved. Polynomial continuation gives the result at special momenta.
