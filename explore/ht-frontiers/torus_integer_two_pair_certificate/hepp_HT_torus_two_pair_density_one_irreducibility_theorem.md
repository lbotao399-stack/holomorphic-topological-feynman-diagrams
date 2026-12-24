# Density-one protection of integer shortest two-pair seams

For the fixed-source torus graph, let B≥2. The number of fully nonresonant, open, shortest two-pair integer seams with (max(|x|,|X|)≤B) at which the signed second and third coefficients could both vanish is **(O(B^{3/2}log B))**, without any bound on y or Y. More precisely the same bound holds for the affected first-coordinate pairs, and each such oriented coordinate pair has at most one integer representative in y,Y for each determinant branch. Because the count of coprime first-coordinate pairs is of order B², the protected set has density one in that arithmetic projection. This is a theorem about the distribution of possible exceptional input bases, not a measure on Gram matrices, an all-pairs closure, an actual exceptional witness, or a uniform-in-shape small-radius estimate.

## Explicit irreducible eliminant

The rational-only theorem states that every remaining physical common zero of S₂,S₃ has rational cosine t. The quartic identity then forces (c=c_*(t)), and substituting that into F gives a polynomial of degree nine in t, with coefficients only in x,X and determinant sign δ. Use
```
P=xX, S=x²+X², E=x²−X², B₄=x⁴+X⁴, C=S−2Pt, h=1−t²,
L=9B₄ C², M=−8P⁴ h² .
```
The eliminant (after multiplication by (8L²/(P²h)) in the compact F formula) is
```
Jδ=−13tE(3L²−2LM−M²)−832tEhL²/C²
    +δ[16(15−13hS/C)L²+8ML(3SC/(P²h)+26t(tS−2P)/C)].
```
All indicated denominators cancel in the integer polynomial ring; the degree-nine coefficient is (832 E P⁸). No factor of this polynomial was inferred from a bounded input scan.

For δ=+1 the specialization (x,X)=(49,2) has full degree nine and is irreducible over the rationals. The exact replay below certifies this via the primitive polynomial modulo 61: its degree is preserved, (gcd(t^{61³}-t,J)=1), and (t^{61⁹}equiv t) modulo J. These are the standard finite-field irreducibility tests in degree nine. By Gauss's lemma, any nontrivial factorization over (ℚ(x,X)) would give two positive-t-degree factors over (ℚ[x,X]), up to a scalar content. The nonzero leading coefficient at (49,2) implies that both factors and that content specialize without degree drop, contradicting the specialization. Thus (J_+) is irreducible over (ℚ(x,X)). The relation (J_-(x,-X,-t)=-J_+(x,X,t)) transfers irreducibility to the other determinant branch.

## Thin-set count

Invert the nonzero leading coefficient and take the integral cover of the (x,X)-plane defined by (J_delta=0). It is generically finite of degree nine and irreducible over Q, hence the image of its rational points is thin (type II). Every physical common root with rational t lies in that image. We use the standard **Cohen bound for integer points of a thin subset of affine space**, as precisely stated by Serre, *Topics in Galois Theory*, 2nd ed., Thm 3.4.4 ([primary theorem and exposition](https://indico.math.cnrs.fr/event/11410/attachments/4760/7351/SerreTopicsGaloisTheory.pdf#page=44)). Equivalently see the Cohen–Serre form in Zywina, [*Hilbert's irreducibility theorem and the larger sieve*, Thm 1.2](https://pi.math.cornell.edu/~zywina/papers/Quantitative-HIT.pdf#page=2). It gives (O(B^{n-1/2}log B)) in an integral n-dimensional box. Here n=2 and the two determinant branches merely double a fixed dependent constant. Degenerate leading-coefficient strata are already outside the fully nonresonant unbalanced basis or contribute separately lower-dimensional sets. The exact narrow shear proof supplies at most one y,Y representative per orientation, so there is no implicit height bound or lift multiplicity in the claim.

The result remains conditional on no unverified general hypothesis: quantitative Hilbert irreducibility is an established theorem specialized here to a newly derived explicitly irreducible primitive polynomial. It does not decide any particular remaining rational common-root candidate.

## Compact exact replay

Standalone executable: [`verify_degree_nine_irreducibility.py`](verify_degree_nine_irreducibility.py).
