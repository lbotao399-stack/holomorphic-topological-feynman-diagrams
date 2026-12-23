# The two exceptional cycles are nonzero on the open stratum

At order seven let the support be $f=0$ and restrict the first-jet locus to the invertible three-space pencils, as in [the comparison with all jets](generic.md). Both exceptional spectra of [the two-scalar bound](doubles.md) give actual classes on this open, in ordinary degree twenty-three and weight fifty-five. We construct two tests using only semisimple matrices. They are independent on the open and jointly injective on the **image from global support**. Their values on the physical order-seven residual are not fixed by this calculation.

## The normal chains

Use the normal Hamiltonian lift (1) of [the resonant calculation](resonances.md#a-normal-lie-algebra-on-a-spectral-chart), with $l=1$ and $N=2,3$. Use the normalized matrix proportional to $\operatorname{diag}(N-1,-N,1)$ with determinant one, choosing the real cube root. In the repeated case this sets the two-by-two traceless part $Z$ to zero. Write $[i,j]$ for the lifted vector of $P^iQ^j$ in the auxiliary plane. Order the labels by $i+j$ and then $i$. A triple in the tables means the exterior product of the three indicated vectors, in that order. Denote the resulting integral three-chains by $C_N$, and the alternating scalar three-cochains in the last column by $\gamma_N$. Terms not listed vanish. The weights are $\sum(i+j-2)=8$ and the total charge is zero.

For $N=2$ the complete list is

| First | Second | Third | $C_2$ | $\gamma_2$ |
|---|---|---|---:|---:|
| $(0,4)$ | $(1,3)$ | $(6,0)$ | $-1$ | $-4$ |
| $(0,4)$ | $(2,2)$ | $(5,1)$ | $3$ | $4/3$ |
| $(0,4)$ | $(3,1)$ | $(4,2)$ | $-3$ | $-4/5$ |
| $(0,4)$ | $(4,0)$ | $(3,3)$ | $1$ | $4/5$ |
| $(1,3)$ | $(2,2)$ | $(4,2)$ | $-6$ | $-4/15$ |
| $(1,3)$ | $(3,1)$ | $(3,3)$ | $8$ | $2/5$ |
| $(1,3)$ | $(4,0)$ | $(2,4)$ | $-3$ | $-4/5$ |
| $(2,2)$ | $(3,1)$ | $(2,4)$ | $-6$ | $-4/15$ |
| $(2,2)$ | $(4,0)$ | $(1,5)$ | $3$ | $4/3$ |
| $(3,1)$ | $(4,0)$ | $(0,6)$ | $-1$ | $-4$ |

For $N=3$ it is

| First | Second | Third | $C_3$ | $\gamma_3$ |
|---|---|---|---:|---:|
| $(0,3)$ | $(3,0)$ | $(4,4)$ | $-5$ | $0$ |
| $(0,3)$ | $(2,2)$ | $(5,2)$ | $2$ | $1$ |
| $(0,3)$ | $(1,4)$ | $(6,0)$ | $-3$ | $0$ |
| $(0,3)$ | $(4,1)$ | $(3,3)$ | $0$ | $0$ |
| $(3,0)$ | $(2,2)$ | $(2,5)$ | $-5$ | $-1$ |
| $(3,0)$ | $(1,4)$ | $(3,3)$ | $-2$ | $0$ |
| $(3,0)$ | $(4,1)$ | $(0,6)$ | $3$ | $0$ |
| $(2,2)$ | $(1,4)$ | $(4,1)$ | $4$ | $0$ |

For labels $(i,j),(u,v)$ the bracket coefficient is $iv-ju$ and the output is $(i+u-1,j+v-1)$. Using this bracket at the front with sign $(-1)^{s+t}$ at positions $s<t$ from zero gives
$$
 \partial C_N=0,\qquad d\gamma_N=0,\qquad
                 \gamma_2(C_2)=28,\qquad\gamma_3(C_3)=7 .          \tag{1}
$$
The [rational checks](two-cycles.log) give ranks $7,1$ for the outgoing and incoming chain maps at $N=2$ and $5,2$ at $N=3$. Appending the displayed chain increases the incoming rank by one in both cases. At $N=2$ the chain is killed by $P\partial_Q$ and $Q\partial_P$. The cochain there takes the bracket of the two quartics and pairs it with the sextic, extended by alternation. The invariant pairing of sextic monomials with first exponents $a,b$ is $(-1)^a/\binom6a$ for $a+b=6$, and zero otherwise. This gives exactly the table, including its signs. Hence both tensors are invariant under the full normal block group in the repeated case, since its scalar subgroup acts trivially.

## Passage to the supported jet complex

Use the two spectral charts of [the rank calculation](doubles.md). In the differential on normal coefficients the extra linear term acts only on the even coefficients $\xi_{ij}$, so $d\gamma_N=0$ continues to hold away from the chosen matrix. The normal torus condition at $N=3$ holds by charge zero. The term $\gamma_N$ contains only the exterior $c_{ij}$ and lies in $\ker H$, where $H\xi_{ij}=(i+j-2)c_{ij}$ and $Hc_{ij}=0$. By specialization to the indicated semisimple matrix and setting $\xi=0$ it is nonzero in cohomology by (1). Indeed the linear term vanishes there, the remaining bracket preserves the number of even letters, and pairing with $C_N$ kills boundaries. On the other hand, restriction to the generic open is zero since three different positive diagonal indices cannot sum to four. Thus $\gamma_N$ spans the local torsion line in degree three found by the first-order ranks. This also explains why the semisimple test suffices at the double root even though the rank proof requires the nonzero nilpotent.

Let $\beta$ be the planar [Metoki cocycle](../../further-twist/coherence/planar.md) in degree nine and weight fourteen, including its two translations. In the supported block model use the degree-three Chern transgression $\eta_3$ with
$$
 D\eta_3=p_2+b^2c_2(M),
$$
where $p_2$ is the second planar curvature polynomial and $b$ the plane constant. After the three shift residues take
$$
                           \eta_3\,\beta\,\frac{\gamma_N}{b}.      \tag{2}
$$
This is a cocycle in the all-negative $b$ row. Indeed $p_2\beta=0$ as both factors already contain both planar translations, and all additional differential terms have a factor $b$. In particular $D\gamma_N=b\,\delta\gamma_N$ with $\delta c_{ij}=\xi_{ij}$. The coordinate scaling of weights two and three gives $24+3\cdot14=66$. The excess is $-6+1+(24-3)-3+(28-9)=32$, so the principal weight and degree are $55,23$.

Forgetting $b$ support and setting $b=0$ gives $\eta_3\beta\,\delta\gamma_N$ up to the common connecting sign. This follows by applying $D$ to (2) before discarding regular powers. The degree-three pure frame coefficient of $\eta_3$ is the primitive, and
$$
                            H\delta\gamma_N=8\gamma_N .            \tag{3}
$$
Consequently the class is nonzero. The same comparison shows that it vanishes on the generic overlap. The support comparisons and the exact sequence on the two charts therefore extend it by the zero class off its spectral chart to a class on the whole invertible open. In the ordered cover at the distinct resonance, and on the determinant normalization in both cases, take all translates under the finite choices. Distinct translates occupy distinct spectral points, since neither unordered spectrum is stable under a nonidentity cube root of unity. The double-root interchange was already accounted for by block invariance. Taking the sum and descending thus preserves a nonzero coefficient at each chosen point. This supplies two independent open classes.

## Direct evaluation on a global class

Restrict a global class to the indicated chart by [the supported comparison](generic.md#comparison-with-all-jets), integrate the shift residue, forget $b$ support and set $b=0$. Apply $H$ on the normal coefficients, specialize the matrix as above and set the even nonlinear coefficients to zero. Evaluate on $C_N$. Equivalently, for a term with two exterior normal inputs and one even one, let $A(U,V;W)$ denote its evaluation with the even slot last. For a displayed triple $U,V,W$ use
$$
 (i_U+j_U-2)A(V,W;U)
 +(i_V+j_V-2)A(W,U;V)
 +(i_W+j_W-2)A(U,V;W),
$$
where $i_U,j_U$ are the exponents of the label of $U$, and likewise for $V,W$. Take the sum with the displayed integer coefficients. The remaining component in
$$
                H^3_{\rm dR}(SL_5)\otimes
                       H^9(\mathfrak{ham}_2)_{14}
$$
is a scalar times the pure frame primitive and the Metoki class. These are the two scalar tests. The constructions are maps on cohomology, and (1)–(3) give respective absolute pairings $224,56$ before any further rescaling of the local generators. They detect the two possible torsion lines in [the global-image bound](doubles.md). Hence the global class lifts from support off the invertible stratum if and only if these two components vanish.

Run `python3 -IB two-cycles.py | cmp - two-cycles.log` for the chain boundaries, the invariant check and the pairings. The classes constructed in (2) live on the open. Extending a class from that open across degenerate pencils is a different restriction problem.
