# A directed finite-width bracket for the second N4 zero

The symmetric original signed N4 scalar has opposite signs of \(A_0\) at actual interior \(c=0.12,0.18\). Directed dyadic numerators, after dividing out only the positive normalization, are

| c | lower | upper |
| --- | ---: | ---: |
| 0.12 | −2407351185376059537082148385 | −906968724373309757911240426 |
| 0.18 | 1897734299155508250257580877 | 2275186187712692093008540640 |

The common denominator is \(2^{96}\). Thus at least one second actual zero lies in \((.12,.18)\), independently of [the open-antipodal continuity argument](N4_SECOND_ACTUAL_SYMMETRIC_A0_ZERO.md). This does not establish uniqueness, simplicity, or the value of \(A_1\) at that zero. The separate beta replay proves the \(A_1\) boundary limit at \(c\downarrow0\) is negative, not its sign in the bracket. Its numerator interval after a positive scaling is [−9474976186371223315080122805, −8988417389145424097238889431] over \(2^{96}\). The same moving half-share continuity proof applies for the kernel of order \(7/2\).

Run `node check-n4-second-finite-width.cjs` and `node check-n4-open-antipodal-next-coefficient.cjs`. Both exact checker hashes and all signed values matched cold replay.
