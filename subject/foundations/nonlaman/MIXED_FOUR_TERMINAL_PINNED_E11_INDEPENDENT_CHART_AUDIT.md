# Independent exact pinned E11 witnesses against the literal JSON files

The pinned scalar-order claim has an ambient cyclicity ingredient, a regular-submodule obstruction, and a Tate concomitant. This capsule checks those exact algebraic ingredients for the literal published data independently of the earlier temporary matrix serialization. It does not replace the physical Stokes/action, tail, and monodromy arguments in the scalar-order proof. The pinned primitive monodromy argument is separately proved in the companion pinned Sp₄ note.

Public input files are `subject/foundations/nonlaman/MIXED_FOUR_TERMINAL_EXPONENTIAL_GLOBAL11_matrix.txt` and its corresponding `_source.txt`. Their uncompressed SHA-256 values are `9d819a33e851055049a95511023512434b48234c04416554c3a8c1fc4fc821e2` and `4b2ff3bb7f67b4a5893dab0bc54ea649dac853786f440ac98c2dd069b6c34fcb`. The matrix is the published compact JSON array of numerator/denominator pairs, not an old packed SymPy expression array. The replays accept these paths as inputs as published and reconstruct exact rational entries. A literal public payload need not be converted by hand or fetched from a historical private fragment.

## Independent coefficient extraction for the rank-two regular obstruction

The prior determinant-pole bound gives numerator degree at most 38 for a horizontal determinant arising from any regular rank-two submodule. At chart-ordinary h=a, use Φ(t) formal fundamental adjoint matrix with Φ(0)=I, and D(t)=((a+t+2)(a+t+3)(a+t+6))^6. Then the coefficient of t^39 in D(t)∧²Φ(t) must kill any initial horizontal determinant. The accompanying direct-file checker computes this coefficient by **ordinary truncated convolution of pairs of matrix entries**; it uses neither Fourier extraction nor a primitive root. It independently obtains the following exact ordered determinants, both of 55×55 matrices:

- (h0,p)=(5,65537): 18129;
- (h0,p)=(7,786433): 426996.

Both are nonzero rational-minor certificates, not statements about p-curvature or modular solutions. NumPy integer product/sum bounds are checked against signed 64-bit overflow for these primes.

## Ambient cyclic rank and exact algebraic Tate check

The direct-file cyclic checker uses exact reconstruction of the algebraic cut row and computes the seventeen Krylov rows with rational Taylor reduction. It obtains 17×17 ordered determinant 53111 at (h0,p)=(16,65521) and independently 257484 at (19,524287). The original characteristic-zero Tate replay independently EXIT0, checking J=(0,0,4/3,4,16,(44−4h)/3), horizontal dual, Green identities, and R J=−(h−5)/(2h).

The independently verified inputs and determinants support the published pinned order proof. The conclusion remains for the fixed physical source and pins only, not arbitrary configurations, and ordinary analytic monodromy dimension is not identified with scalar derivative order.
