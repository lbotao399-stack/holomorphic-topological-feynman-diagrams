# Exact logarithmic coefficients through degree eight

The fixed-source convergent logarithmic coefficient B(v) has two further exact brackets:

- 889674562998730718 < −[v^7] B(v)/π² < 889674562998730719.
- 3961568989619960199 < [v^8] B(v)/π² < 3961568989619960200.

The complete sign sequence from degree two through eight is +, −, +, −, −, −, +. On the real axis, B(v)/(π²v²)>220000 for 0<|v|≤10⁻⁴. The exact coefficient calculation and scalar tail use the circle bound from [the previous sign proof](SIX_LOG_COEFFICIENTS_AND_LOCAL_SIGN.md). This is not a sign result for the full amplitude. Reproduce with `python check-local-log-sign.py AFFINE MANIFEST < STREAM` for the envelope and `python check-eight-log-coefficients.py AFFINE MANIFEST < STREAM` for the coefficients and improved bound. Independently replayed with the protected inputs, which are not distributed.
