# A distinct physical N6 interior-origin restored half-branch

Use the original signed N6 cut, two direct attachments and three unmoved subdivided attachments. Put the direct pins at the first two equilateral vertices; put the three subdivided pins in arbitrary sufficiently small disjoint angular perturbations around the third vertex. The clustered configuration is used only to evaluate a limit, not as the physical distinct result. The moving pin is the fourth subdivided attachment.

## Actual N6 coefficients

In the recurrence of [the original recurrence](ANTIPODAL_BRANCH_TABLE.md), take k=3 and expand the original signed Wick numerator at e=1−D. Divide by e if needed (the p=0 numerator cancels that factor exactly). In units Γ(p+3/2), the three resulting spectral polynomial rows, multiplying ε^p D^(−p−7/2), are
p=0: [225/32, −27/16, −3/32];
p=1: [−175/8, 95/4, −39/8];
p=2: [63/8, −49/4, 35/8].
For exact reconstruction, use m=2p+1, j=2−p, and K coefficient table L[3,n] from that recurrence. For each signed v^l coefficient b_l (l=m or m−1), expand (1−Y)^(p+3−l), replace each Y^(l+r) by L[3,l+r]D^(−l−r), and multiply by b_l (1−D)^(l−p−1) after canceling the spectral 1/2 against the transformation 2. This reproduces all three displayed rows with a common D^(−p−3) before including the square root.

In a nonantipodal interior-origin shape the radial density f(T) is analytic. Substituting T=(D−ε)/(1−ε), the original local sum cancels both ε^−5/2 and ε^−3/2 exactly; its ε^−1/2 coefficient is Γ(3/2)(3f₀/2+2f₁+4f₂), where f₂ means the T² coefficient. One can verify by inserting each f_r(D−ε)^r/(1−ε)^(r+1) and integrating its D monomials at the lower endpoint. The analytic constant, however, comes only from the p=0 row and is the corresponding global finite part, as explicit ε^p with p>0 kills any analytic constant and half-powers do not mix with integers.

## Cluster limit and exact positive finite part

At the equilateral cluster limit the three path fractions aggregate to shape 3/2, as do both direct fractions individually. The resulting triangle measure is a fixed positive multiple of p times Dir(1/2,1/2,1/2), where p=t₁t₂t₃ and q=3s, s=t₁t₂+t₂t₃+t₃t₁. Let P_r=E[pD^−r], G=E[D^−1/2], H=E[D^1/2] in this normalized Dir-half law. We use the independent G identity and Gauss transport proved in [the original-kernel N4 transport](EQUILATERAL_N4_ACTUAL_RESTORED_BRANCH.md). All other equations here come from this actual N6 weight and rows.

In units of the positive shape constant times Γ(3/2), the analytic constant at h=−1 is the analytic sector of (171P_(5/2)−90P′_(5/2)−3P_(3/2))/32 there, since P_(7/2)=(1+2θ/5)P_(5/2). The Wright–Fisher moment identity 3(n+1)E[p s^n]=(4n+9)E[s^(n+2)]−(n+2)E[s^(n+1)] gives, by direct comparison of Taylor coefficients,
P_(5/2)=(16/81+4h/27)G″+(20/(81h)+10/27)G′+2G/(27h).
Alternatively, averaging L(D^(1/2))=0 gives
P_(3/2)=[(G+I)/λ+(-6H+2G+4I)/λ²]/3,
with λ=3h and I=E[D^−3/2]=(1+2θ)G. Thus at h=−1, P_(3/2)=(−2G′−6H)/27. Combining, the analytic constant is
[−(40/9)G‴−16G″+(452/9)G′−6G+(2/3)H]/32,
using only analytic-sector jets for G. The value H(−1)=E√T is finite and strictly positive by dominated convergence.

Use c=√27/2 and the exact transported analytic sector G=A[mp y₀²−mn y₁²] from the N4 proof. Taylor jets of A y₀² divided by A(−1) are 1,1/4,5/8,0 in orders 0–3; those of A y₁² are c times 0,1,−1/2,81/10, from y₁²=t^(1/2)F₁(t)^2 and t=(27/4)(1−ε)ε². The derivative row on these bases is respectively −31/9 and (200/9)c, after dividing out A(−1). Thus the G contribution to the numerator is A(−1)mn[(31/9)|p/n|−(200/9)c] in the connection notation (this p is a transfer-matrix entry, not the product of shares). It is strictly positive since mn<0 and |p/n|=(√3/8)[Γ(1/4)/Γ(3/4)]⁴<(200/31)c.

Exact elementary certificate for the last bound: for the same positive central-binomial series ∫₀¹(1−x⁴)^−1/2 dx, sum the first 4096 terms with upper rounding on a dyadic scale P=2^80, starting a=P and using ceil(a/(4j+1)) in the sum and ceil(a(2j+1)/(2j+2)) for the next a. The upper numerator is 1579607756377904538744247, and dividing by P is <13067/10000. The tail is ≤1/(2√(3·4095))<46/10000 by the central-binomial bound. Hence the integral is <164/125. With π>157/50 verify exactly 256(164/125)^4/(157/50)^2<2400/31. This is the required gamma fourth-power bound. Both the G and H contributions are therefore positive.

## Transfer to actual distinct circle pins

Condition on the Dir(1/2,1/2,1/2) internal fractions within the three-path group. The effective third vertex is their convex combination, uniformly close to the equilateral vertex when the three actual unit-circle pins are close to it. The original unit-circle identity q=1−|Z|² remains exact, and the aggregate groups now form a triangle with origin uniformly strictly in its interior. The triangle analytic finite-part proof in the N4 corrected note works also for an effective vertex not on the circle and for each shape weight +1/2 used here: local affine density and common-disk subtraction are uniform, and the exterior edge-sector integrals have the same fixed integrable reference factors. Thus the finite part is continuous uniformly in the internal fractions, and averaging preserves positivity for sufficiently small distinct perturbations, even allowing both direct pins to vary slightly. The true physical factor √ε converts this nonzero analytic constant to a genuine ε^1/2 term. The lower normalized ε^−1/2 term becomes analytic, and the other potentially divergent rows canceled above. No numerical perturbation radius, generic sign at all pentagons, or nonphysical use of the coincident pins is claimed.

Replay the exact upper Gamma-ratio guard with `python check_n6_positive_finite_part.py`.
