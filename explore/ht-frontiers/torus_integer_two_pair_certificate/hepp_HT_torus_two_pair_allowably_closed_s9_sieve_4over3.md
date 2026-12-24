# Sharper unconditional rarity via S₉ monodromy and the polynomial sieve

For the fixed-source torus problem the number of integer first-coordinate pairs with (max(|x|,|X|)≤B) that can support a fully nonresonant **open two-pair shortest shell with simultaneous signed S₂/S₃ cancellation** is
`O_ε(B^(4/3+ε))`
for every ε>0. The same bound holds for possible integer seams with no bound on y,Y, because at most one representative per pair and determinant sign can pass the exact narrow shear test. This improves the previous O(B^(3/2) log B) thin-set bound and is **unconditional**. It does not count true action gaps or claim to find a simultaneous zero.

The input is [Bonolis, Santens, and Woo, *Integral points on thin sets of type II: a Galois-group-dependent polynomial sieve*, arXiv:2612.18231, Theorem 1.1](https://arxiv.org/html/2612.18231v1#Thmtheorem1). Their theorem is unconditional for monic (1,n)-allowably ℚ̄-closed polynomials. We verify that technical hypothesis here rather than assuming genericity.

## Explicit eliminant, monification, and generic S₉

Let (J_delta(x,X,t)) be exactly the degree-nine eliminant in the density-one note, obtained by substituting the critical shear and clearing denominators. Any integer physical candidate has rational t by the prior rational-only theorem. Write (a(x,X)) for its leading coefficient (832(x²-X²)(xX)^8). For nonzero a, rational t gives an integer root (Y=a t) of the monic integral polynomial (a^8 J_delta(x,X,Y/a)). Its degree-nine splitting field over Q(x,X) equals that of Jδ. The singular leading-coefficient strata are already outside these nonresonant candidate pairs. The sign involution (J_-(x,-X,-t)=-J_+(x,X,t)) transfers all statements, so take δ=+1.

At the fixed rational specialization (x,X)=(49,2), exact squarefree degree-nine reductions have factor degrees [9] modulo 61 and [2,7] modulo 41. Frobenius cycle types give a 9-cycle and an element (2)(7) in the characteristic-zero specialized Galois group. The group is transitive; it cannot be imprimitive, since nine letters could then only be partitioned into three blocks of three, and the wreath-product order has no factor 7. It contains a transposition by taking the seventh power of (2)(7). A primitive subgroup containing a transposition is S₉: the graph of conjugate transpositions has block components, so is connected, and connected edge transpositions generate S₉. The specialized Galois group embeds into the generic group by the usual separable-specialization decomposition argument (equivalently, restrict the étale splitting cover on the discriminant complement to the point). Hence the generic group is also S₉.

## All linear projections retain full geometric monodromy

The symbolically checked witnesses modulo 11 are
```
(x,X,t)=(3,5,3): gcd_t(J,J_t)=t−3, (J_x,J_X)=(1,1), J_tt=1;
(x,X,t)=(3,7,7): gcd_t(J,J_t)=t−7, (J_x,J_X)=(5,4), J_tt=7.
```
Both polynomials keep degree nine. Fix x=3 and apply multivariate Hensel to J=J_t=0 in (X,t), using nonzero Jacobian determinant (J_X J_{tt}). This lifts each witness to characteristic zero. They remain simple double roots, with no other multiple root (good reduction bounds the degree of gcd at most one) and leading coefficient nonzero. These are smooth points of simple branch divisors. Indeed J_t solves for a local critical t by the implicit function theorem and the branch equation is the critical-value J=0, whose gradient is (J_x,J_X); the single double root gives local inertia a transposition. The two branch tangents are nonparallel because their gradient determinant is a unit already modulo 11.

Now fix *any* nonzero rational linear form ℓ in x,X and choose an independent linear form m. At least one of these simple branch components dominates the ℓ-line, as otherwise its tangent at the lifted point would lie in the parallel lines ℓ=constant, impossible for both. Work over the generic fiber with constants algebraic closure of (ℚ(ℓ)). This horizontal simple branch is still a geometric simple branch in m: the generic fiber passes through the smooth open part of the branch and the dominant map of that curve to the ℓ-line is generically separable in characteristic zero. Its inertia is therefore a transposition. The resulting geometric splitting group is a normal subgroup of the generic S₉ (constant algebraic base extension is normal). Since it contains a transposition, it is the whole S₉. In particular, writing Ω for the generic splitting field, every linear projection obeys
`Ω ∩ overline(Q(ℓ))(m) = Q(ℓ,m)`.
The same argument supplies geometric irreducibility over the constant algebraic closure and hence absolute irreducibility of the monic polynomial.

Suppose a nontrivial intermediate subextension of the splitting field could be presented by a polynomial omitting m after a rational linear change. A generator would then be algebraic over Q(ℓ), contradicting the intersection equality. Swapping the coordinates gives the same result for a polynomial omitting ℓ. Thus the splitting field is strongly 2-genuine in every rational linear coordinate system, i.e. the original degree-nine root extension is (1,2)-allowably ℚ̄-closed in the terminology of the cited theorem. This checks the full hypothesis, without any GRH assumption or inference from generic polynomials outside this problem.

Apply Theorem 1.1 with n=2 to the monic integral eliminant. The number of integer (x,X) in the box admitting the requisite integer monic root is Oε(B^(4/3+ε)). Physical candidates are a subset. Each surviving horizontal coordinate pair has at most one integer vertical representative per determinant branch by the exact shear interval; multiplying by the fixed orientation multiplicity preserves the bound.

## Exact small-prime replay

Standalone [prime-factor and branch-point replay](verify_S9_and_simple_branches.py).
