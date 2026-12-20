# Fixed complex sources require scalar ODE order at least fourteen

For the four-terminal amplitude with ordered collinear pins (1,2,3), fixed holomorphic source coefficients (1,i,−2−2i)/100 give an unconditional order lower bound of fourteen, even over algebraic coefficient fields. A simpler order-twelve fixture first establishes the mechanism; the last section gives the stronger choice. In both cases the upper bound and the exact minimal order remain open.

This is an exact lower bound for the actual uncut displacement amplitude with three fixed nonzero **complex** holomorphic branch sources, not a claim about the real one-active-source fixture and not a finite polynomial-degree witness. Fix d=(1,2,3), the same fourth-terminal real displacement, and actual source coefficients β=ε(1,i,−2−i) in order (c arm, first z arm, second z arm), ε=1/100. The pinned graph factor and explicit product of sources are nonzero constants and can be divided out. Let z=−σ=−δ². Every homogeneous scalar annihilator of the physical F(z) with coefficients algebraic over C(z) has order at least 12. This is a leading-characteristic obstruction, not a computation of the minimal order, the full formal type, or six independent simultaneously observed physical branches.

## Sectorial continuation with a fixed physical cut germ

Use the same first-support cut germ ρ and onset coordinates U,θ as in the [all-positive real-source continuation](MIXED_FOUR_TERMINAL_ALL_POSITIVE_SOURCE_IRREGULAR_BRANCH.md). Put h=−R², R=r e^(iφ) for large positive r and a fixed angle −π<φ<π. Start from the negative real h ray at R=r and turn R continuously to r e^(iφ). On the dragged radial U=V e^(−iφ), 0≤V≤r0 (fixed small r0), then the radius-r0 arc back to the positive interval, the D′ roots in V are 1/(a e^(−iφ)±ir), uniformly near the positive/negative imaginary axes and not meeting the radial. The P root in V is −e^(iφ)/[T_θ(r²e^(2iφ)+a²)]; its imaginary sign is that of sin φ. It starts on the negative real ray and does not meet the positive V ray for any of the strict intermediate angles. Z has its fixed endpoint root outside r0. This proves the contour transport exactly for the chosen angles. A tiny inner detour, if desired, can be placed on the opposite side of the P root as in the positive-real loop proof; it is algebraically small and irrelevant to the saddle. The fixed arc and positive terminal segment have κ uniformly bounded, so their contributions and any fixed h derivatives are at most polynomial in r.

On the radial set U=u/R and write V_θ=(a+b)θ+(a+c)(1−θ), T_θ=θ/(b−a)+(1−θ)/(c−a). On bounded u,
κ=−R f(u)+(a+u²V_θ)/(1+u²)−2au²/(1+u²)^2+O(r^−1), f(u)=u/(1+u²).
The error κ+R f(u)=O(1) is uniform along the entire dragged radial, since U=u/R, u f(u)≤1, and the denominator's relative perturbation is O(1/r). At the unique u=1 maximum f=1/2, the order-one correction is V_θ/2. The saddle branch of √P carries the continuous factor R^(1/2) (from its initially positive value); D′ and Z have their usual positive leading values at u=1. Thus the steepest-descent calculation uses the same nonzero graph-normalized radial prefactor as in the negative-source proof.

## Six exact sectorial actions

Avoid angles where Re(β_i e^(iφ))=0. Define I={i:Re(β_i e^(iφ))<0} and A=−Σ_{i∈I}β_i. For each angle used below I is nonempty and Re(A e^(iφ))>0. Near the saddle, each selected exponential factor exp(β_i κ) dominates its fixed terminal exponential; for an unselected factor the terminal exponential dominates. Therefore
G(κ)∼[8(−1)^|I| exp(Σ_{i∉I}β_i a_i)/(R³ ∏β_i)] e^(−A κ)
at the saddle (away from u=1 replace the prefactor 8 by f(u)^−3 before taking the limit). The same source split gives uniform absolute bounds for G and each fixed derivative: off the saddle they are bounded by a polynomial in r times exp[Re(A e^(iφ)) r f(u)]. Thus there is a strict exponential gap off any fixed u=1 neighbourhood. The Gaussian with complex parameter A e^(iφ) has positive real part, and the θ weight is integrable. Directly scaling u−1 by √r gives the exact sectorial leading coefficient
C_G(h) ∼ −ℐ_I R^−3 e^(A R/2),
ℐ_I =
[2√(2π)(−1)^|I| exp(Σ_{i∉I}β_i a_i)]/[√A (∏β_i)(b−a)^(3/2)(c−a)^(1/2)]
×∫_0^1 √[θ/(1−θ)]√T_θ·e^(−A V_θ/2)dθ.
Choose √A as e^(−iφ/2) times the square root of A e^(iφ) of positive real part. In particular this is not a formal candidate: |Im A| V_θ/2≤0.02 for the specified sources, so the angular integral has strictly positive real part, and its remaining prefactors are nonzero. The relative K density has already been differentiated into the compact form with source factor G+2κG′; its saddle ratio to C_G is O(1/R), with the same exponential gap in the complementary region. Directly differentiating fixed local contours gives R^j C_G^(j)/C_G→(−A/4)^j, for the same reasons as in the real-source rate proof: Rκ_h→1/4, G^(j)/G→(−A)^j at the saddle, and every higher phase derivative or algebraic derivative is smaller. These limits use uniform analytic Laplace domination, not differentiation of a guessed asymptotic. Therefore the actual continued divided jump satisfies
ρ(h)∼−(A²/12)ℐ_I R^−1 e^(A R/2),
R^j ρ^(j)(h)/ρ(h)→(−A/4)^j.

Choose the following exact angle representatives:
φ=−150°,−105°,−45°,30°,75°,135°.
For β/ε=(1,i,−2−i), the selected subsets are respectively {1},{1,3},{3},{2,3},{2},{1,2}. These give the six A/ε values −1,1+i,2+i,2,−i,−1−i. All sign tests are elementary trig and none uses a Stokes ray. They are actions of this physically continued cut germ in six directions; we do not treat them as six independent germs solely because their sector limits differ.

## Tame physical germ and the algebraic-coefficient order bound

The principal F at infinity has a convergent analytic-plus-log germ, with constant term −2C∞,G/3, and its large-loop difference S has leading q1/z up to constant phase, q1=−(2/3)∫w_base[G(M)+M G′(M)]. Both are nonzero for the given complex sources. Indeed for any relevant real M and split box, |Φ|≤d3Σ|β_i|<0.13, so |G−1|<0.15 and |M G′|<0.15 by e^t≤1/(1−t). This gives strictly positive real part both for the integrand determining C∞,G and for G+M G′ determining q1.

Let L be the minimal monic algebraic-coefficient scalar annihilator of the principal F (existence follows from [proper holonomic integration](MIXED_FOUR_TERMINAL_FINITE_SOURCE_HOLONOMY.md)). The lowest-threshold loop g fixes its own jump Δ because that physical logarithmic coefficient has an analytic onset; hence a finite power g^m fixing the coefficients gives Δ=(g^m−1)F/m in ker L. Similarly the infinity loop γ acts by F↦F+S fixing S, so a finite coefficient-preserving power shows S∈ker L. Then γ^−1 F=F−S is annihilated, so γL is also a monic annihilator of F. Uniqueness by subtraction at minimal order implies γL=L: the coefficients are unramified at infinity, with integer Laurent degrees. This is not an assumption that arbitrary algebraic coefficient sheets coincide. It ensures every above annular continuation of Δ is annihilated by the same local L.

Write L=Σ_j a_j(z) D_z^j and d_j=deg_∞ a_j∈Z for the active coefficients. Let m=max_j(2d_j−j). At z=−R² with complex R on any of the indicated sectors the same leading characteristic polynomial is
P(X)=Σ_{2d_j−j=m} [lim R^−2d_j a_j(−R²)] X^j.
Its coefficients and m do not depend on the chosen ray (integer Laurent powers), and all active j have the same parity. Dividing the differential equation for ρ by R^mρ gives P(−A/4)=0 for each A above. By parity this gives the reflected roots as well: ten distinct nonzero roots, ±(ε/4){1,1+i,2+i,2,i}. Separately the principal F tends to a nonzero constant with derivatives O(log r/r^(2j+2)), forcing the constant coefficient a0, if present, to have 2d0≤m−3. The tame S~const/z then isolates any attempted active j=1 term at size r^(m−3), while a0S and every j≥2 term are smaller; hence j=1 is also inactive. Thus P has a double zero at 0. Its degree is at least twelve, and so is the order of L. This lower bound has no denominator or polynomial-degree cap. The ten nonzero values are **characteristic roots implied by observed sectorial actions**, not ten asserted solution branches nor an entire Stokes matrix.

## Short exact sector and root-set replay

```python
import sympy as s
beta=[1,s.I,-2-s.I]; out=[]
for angle in [-150,-105,-45,30,75,135]:
    w=s.expand_complex(s.exp(s.I*s.pi*s.Rational(angle,180)))
    signs=[s.sign(s.simplify(s.re(t*w))) for t in beta]
    assert 0 not in signs
    A=-sum(t for t,sg in zip(beta,signs) if sg==-1)
    assert A and s.sign(s.simplify(s.re(A*w)))==1
    out.append(s.expand(A))
assert out==[-1,1+s.I,2+s.I,2,-s.I,-1-s.I]
assert len(set(out+[-t for t in out]))==10
assert (2+s.sqrt(5))*s.Rational(3,100)<s.Rational(13,100)
```
This is an exact sign and distinctness check supplementing the analytic contour and Laplace proof; no fit to numerical sector growth values is used.

## Stronger explicit fixture: unrestricted order at least 14
Keep all pins unchanged and instead choose β=ε(1,i,−2−2i), ε=1/100. For φ=−150°,−120°,−45°,30°,60°,135° the negative-projection subsets are unchanged in order ({1},{1,3},{3},{2,3},{2},{1,2}); the action list A/ε is now −1,1+2i,2+2i,2+i,−i,−1−i. None of these values is the negative of another. Thus their reflections furnish **12 distinct nonzero characteristic roots**, and the same double zero implies order ≥14 even over algebraic coefficients. Every analytic nonvanishing test persists: |Im A|V_max/2≤0.04, and d3Σ|β_i|<0.15 implies both C∞,G and q1 nonzero by the same elementary uniform bounding proof. This is the stronger example obtained by the same six-sector method. Exact checks:

```python
import sympy as s
beta=[1,s.I,-2-2*s.I]; out=[]
for angle in [-150,-120,-45,30,60,135]:
    w=s.expand_complex(s.exp(s.I*s.pi*s.Rational(angle,180)))
    signs=[s.sign(s.simplify(s.re(t*w))) for t in beta]
    assert 0 not in signs
    A=-sum(t for t,sg in zip(beta,signs) if sg==-1)
    assert A and s.sign(s.simplify(s.re(A*w)))==1
    out.append(s.expand(A))
assert out==[-1,1+2*s.I,2+2*s.I,2+s.I,-s.I,-1-s.I]
assert len(set(out+[-t for t in out]))==12
assert (2+2*s.sqrt(2))*s.Rational(3,100)<s.Rational(15,100)
```

A [direct complex contour check](mixed_four_terminal_complex_contour_replay.py) integrates the radial, return arc, and terminal segments on two sectors. It confirms the complex leading phases; the lower-bound proof does not rely on numerical convergence.
