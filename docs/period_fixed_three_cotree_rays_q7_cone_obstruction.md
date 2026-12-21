# Three fixed right-star cotree rays leave the positive ζ(5) cone at q=7

Use the ordered q5 positive triple P,Q,R and the q5→q6 cotrees C_P=(0,3,6,7,9), C_Q=(0,2,5,7,8), C_R=(1,5,6,7,8) in zero-based K3,3+e indices. At each q≥6 take the original q5 label plus (q−5) times its fixed cotree indicator. Every graph is strictly convergent and exactly right-star balanced by the prior cotree-selection theorem. The corresponding canonical prism exponent labels for q≥6, writing n=q−6, are:
X: (1,4,4,4,2,2,1,5,1)+n(0,1,1,0,0,1,0,1,0), beta 1/(q−2).
Y: (2,2,4,3,3,3,3,1,3)+n(0,0,1,1,1,0,0,0,1), beta 1/2.
Z: (1,2,4,3,3,3,4,2,2)+n(0,0,1,1,0,0,1,0,1), beta 1/[(q−3)(q−4)].
These affine formulas follow from the same single-term star and beta map. To certify canonical orbit for every q≥6, compare each permuted affine row against the listed affine row: at the first entry where the pair (constant,slope) differs, both differences are nonnegative and at least one positive (if tied at n=0, the usually canonical row is verified by direct lex comparison). All prism automorphisms pass this finite test. Thus right-star reduction along these rays is completely uniform.

The q7 source labels and actual vectors (rational, ζ3, ζ5) are:
X7=(6,1,1,5,2,4,6,3,2,5): (97/559872000,0,0).
Y7=(6,1,4,2,3,5,3,5,4,2): (4069/115473600,12017/119750400,−5/33264).
Z7=(4,3,2,2,3,6,4,5,4,2): (−78937/14370048000,−79297/2694384000,59/1496880).
Source convergence minimum is 1 for each. The three exact prism rows were read from the established explore/circuit-general/cores/tables/prism_q7.json on the research branch; no q7 census or recomputation.

The obstruction requires only the two irrational columns. Cancelling ζ3 with nonnegative weights y,z on Y7,Z7 gives y=(79297/2694384000)/(12017/119750400) z. The resulting ζ5 coefficient equals −2714933/581612225040 times z (equivalently the signed three-channel cancellation below); hence strictly negative when z>0. If z=0 then y=0 and X7 is purely rational. Therefore no positive formal ζ5 isolation is possible on these fixed three rays at q7, even if rational cancellation is not imposed. The integer null vector of the lower two rows, normalized as a primitive vector, is (−338579963075,3553615758,12116921355), with surviving value −2714933 ζ5/48. Signs are mixed. This is a coefficient-cone obstruction, not a number-level independence claim, and it does not rule out choosing different cotrees adaptively.

Minimal three-row certificate reads these exact archived prism entries (and the respective beta factors 1/5,1/2,1/12):
[[[1,2,5,4,3,3,5,2,3],{"1":"-78937/1197504000","z3":"-79297/224532000","z5":"59/124740"}],[[1,5,5,4,2,3,1,6,1],{"1":"97/111974400"}],[[2,2,5,4,4,3,3,1,4],{"1":"4069/57736800","z3":"12017/59875200","z5":"-5/16632"}]]
The q6 three-row certificate proved actual cone membership at the preceding level, so this is a genuine failure of the otherwise uniform fixed-ray mechanism.