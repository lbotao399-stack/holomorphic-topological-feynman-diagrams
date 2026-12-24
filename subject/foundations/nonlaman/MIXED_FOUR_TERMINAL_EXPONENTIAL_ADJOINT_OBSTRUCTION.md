# Exact negative rational-adjoint certificate for the pinned fixed-source E11 block

For the materialized pure exponential 11-dimensional connection at β=1, d=(1,2,3), there is **no nonzero rational horizontal dual over C(h)**, hence none over Q(h). This is not a claim over arbitrary ramified algebraic functions of h, not an irreducibility result, and not a physical scalar order result. The fixed-source 14–18 interval is unchanged.

Use the exact generic G/source payload and conventions in [the exact generic chart and source](MIXED_FOUR_TERMINAL_EXPONENTIAL_GLOBAL11.md): Y′=G Y and a dual column u solves u′=M u with M=−G^T. The source row is irrelevant to absence of a horizontal dual on this full exponential module. Every point tested below uses the materialized rational matrix, not a matrix re-fit from the h fibres.

## Exhaustive pole and growth certificate

The exact common denominator of G has finite support h=0,1,2,3,4,6,9,−2,−3,−6 and the degree-16 factor P16. At an ordinary finite point the homogeneous system has no poles. At a simple pole λ, a nonzero solution with leading Laurent exponent p must satisfy p w0=M_res w0. The residues at 1,4,9 have characteristic polynomial λ^11 (rank3), and at 2,3,6 have λ^9(λ−1)^2 (rank2). The P16 residue, calculated in Q[h]/P16, has rank1 and trace +1, hence also no negative eigenvalue. None of these simple poles permit rational poles. The P16 statement holds at every root: the polynomial is squarefree and the exact residue identity in its quotient gives rank at most one and trace exactly 1.

For a higher-order point build the coefficient jet block of the local equation. If the local coefficient matrix M(t) has pole order r, put u=t^p Σ_{n≥0}w_n t^n, w0≠0. Writing out the coefficient of t^(p−r+j) gives the homogeneous block equations
−Σ_{l=0}^j M_{−r+l} w_{j−l} + (p+j−r+1) w_{j−r+1}=0,
with nonexistent negative indices omitted. Use j=0,…,ell and stack w0,…,w_ell. Let T(p) be this exact polynomial block. The code below constructs U(p) over Q(p) and **verifies the complete rational identity U(p)T(p)=(I_11,0)**, not merely a pivot-rank calculation. Provided the denominators of U do not vanish after specialization, this identity would force w0=0, contradiction. Thus each admissible integer leading exponent is a root of the recorded common denominator. This is an upper pole bound and does not assert that every root occurs.

The pinned selector results are:

| point | local chart | r | ell | allowed integer leading exponents from the verified denominator |
|---|---|---:|---:|---|
|0|t=h|2|2|0|
|−2|t=h+2|3|4|0,−1,−2,−3|
|−3|t=h+3|3|4|0,−1,−2,−3|
|−6|t=h+6|3|4|0,−1,−2,−3|
|∞|t=1/h|4|5|−1,−2,−3,−4|

The denominators at 0 and the three negatives are p and p(p+1)(p+2)(p+3) respectively. At infinity the verified fraction-free identity uses, up to a nonzero constant,
(p+1)^3(p+2)^4(p+3)^3(p+4)(48p+347)(5100p³+64958p²+234685p+256283).
The last cubic has no rational roots by exact factorization. At infinity the matrix used in the jet equation is **−t^−2 M(1/t)** (chain rule), so p=−4 corresponds to growth h^4, not decay. Consequently every candidate rational vector is N(h)/D(h), with D=(h+2)^3(h+3)^3(h+6)^3 and each of the eleven numerator degrees at most 13.

## Exact bounded rank obstruction

Let P be the monic common denominator of G. The entire homogeneous coefficient system after clearing is
P N′ + [ P G^T − (P/D)D′ I ] N=0.
Here P/D is a polynomial and there are 154 scalar numerator coefficients. For a negative certificate it suffices to impose any set of exact evaluations of the rational equation N′+[G^T−(D′/D)I]N=0 at ordinary h. At p=65521 the 18 values [5,7,8,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24] give a 198×154 matrix of rank exactly154. This proves full column rank over Q and over C: reduction of an explicitly nonzero rational minor uses only denominators evaluated at good values, so its finite-field nonzero determinant implies the rational determinant is nonzero. No inference from a modular zero or from sample interpolation is made. The source pairing with rational exponential adjoints is therefore vacuous.


## Standalone exact replays

The [simple residue replay](MIXED_FOUR_TERMINAL_EXPONENTIAL_ADJOINT_simple_residues.py) reads the adjacent exact matrix. The other scripts take its filename as argument 1:

```sh
for h in 0 -2 -3 -6; do
  python MIXED_FOUR_TERMINAL_EXPONENTIAL_ADJOINT_finite.py MIXED_FOUR_TERMINAL_EXPONENTIAL_GLOBAL11_matrix.txt "$h"
done
python MIXED_FOUR_TERMINAL_EXPONENTIAL_ADJOINT_infinity.py MIXED_FOUR_TERMINAL_EXPONENTIAL_GLOBAL11_matrix.txt inf
python MIXED_FOUR_TERMINAL_EXPONENTIAL_ADJOINT_modular.py MIXED_FOUR_TERMINAL_EXPONENTIAL_GLOBAL11_matrix.txt 65521
```

An independent cold replay reproduced all local selectors, the rank-one trace-one residue in the full degree-sixteen quotient, the exact irregular-chart growth bound at infinity, and the modular rank 154. The pivot-selected minor of the 198-row system has determinant 23247 modulo 65521 in its pivot order. As a separate ordered submatrix witness, the first fourteen ordinary points give determinant 42274 modulo 65521 (and 45841 modulo 64013) in natural row order.

## Extension to finite algebraic-function adjoints

The rational adjoint obstruction extends to all finite algebraic-function field extensions of C(h), for the same fixed β=1, d=(1,2,3) chart. This is a separate conclusion from the rational test and uses only its already verified finite-point leading-exponent certificates. It is not a statement about adjoints with essential exponential factors or the scalar order of the chosen physical period.

Let u be a nonzero horizontal dual vector whose components belong to some finite algebraic extension of C(h). At each finite h=a, choose any local place above a. The components have convergent Laurent–Puiseux expansions in t=h−a, with rational exponents and finitely many negative terms. Group the vector terms by exponents modulo the integers. Every nonzero group separately solves the local linear equation because differentiation shifts exponents by an integer and multiplication by the rational coefficient matrix preserves the residue class. This statement is component-wise and remains valid if a leading term cancels in some entries; a nonzero class has a well-defined lowest vector exponent and nonzero leading vector.

At an ordinary finite point a Puiseux group whose leading exponent p is nonintegral would give derivative degree p−1 while the right hand side starts at p, impossible. At a true or apparent point of the materialized chart use exactly the prior local adjoint block calculations. Their recurrence derivation imposed no integrality assumption on p, so the same selector certificate is necessary for a Puiseux leading exponent. The complete finite list is:

- h=0: the exact selector denominator is p, so only p=0.
- h=−2,−3,−6: the exact selector denominator is p(p+1)(p+2)(p+3), so only integer p.
- h=1,4,9: the simple adjoint residues are nilpotent, so only p=0.
- h=2,3,6 and the roots of P16: the simple adjoint residue spectrum is contained in {0,1}, again integral. For P16 the residue identity was verified in the full quotient, not merely at one numerical root.

Therefore no nonintegral Puiseux group can occur at any finite point. The argument applies to every continuation of the original algebraic solution, so the finite extension generated by its components is unramified above every point of A¹_C. Indeed the local embedding giving any branch places all component germs inside C((h−a)); their generated field has no local ramification there. A connected finite cover of P¹ over C cannot branch only at infinity: restricting away from infinity gives a connected finite étale cover of the simply connected complex affine line, hence degree 1. Equivalently Riemann–Hurwitz with only one possible branch value forces degree 1. It follows that every algebraic horizontal dual of the chart would already be rational over C(h). The previously verified full-rank 154-variable rational box excludes it.

The extraneous rational root −347/48 in the infinity selector is irrelevant: finite points already force unramifiedness globally for an algebraic vector. Do not assert all formal adjoint germs at infinity have integer exponents, and do not apply this proof to a vector multiplied by a nonalgebraic scalar exponential. Also, a rational-polynomial hyperexponential *direction* could define a quotient without itself being an algebraic horizontal vector; that separate issue is not decided here.
