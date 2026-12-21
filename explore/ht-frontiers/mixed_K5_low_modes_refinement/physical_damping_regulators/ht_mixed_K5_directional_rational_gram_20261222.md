# Rational triangle-law Gram and explicit support for positive retention

Let P=|Y|, Q=|U|, D=|Y−U| for the two tangent vectors in R².
Polar coordinates integrate the common rotation to 2π. For
relative angle θ∈(0,π), there are two reflected angular sheets
and D²=P²+Q²−2PQ cosθ, so dθ=D dD/(PQ sinθ). Hence

 dY dU = 4π P Q D / |det(Y,U)| dP dQ dD.

Writing T=P+Q+D and p=P/T,q=Q/T,d=D/T, the three-side Jacobian
is T². Heron's formula gives
 |det(Y,U)|=T²/2 sqrt[(1−2p)(1−2q)(1−2d)].
The resulting density is
 8π T³ p q d / sqrt[(1−2p)(1−2q)(1−2d)] dT dp dq.
In particular direction and radial size are exactly independent.
With a=1−2p,b=1−2q,c=1−2d, their domain is the positive simplex
a+b+c=1 and the planar Jacobian is 1/4. The direction law is
proportional to (1−a)(1−b)(1−c) times Dirichlet(1/2,1/2,1/2).

The stdlib exact checker weights the normalized Dirichlet law
by pqd=(1−a)(1−b)(1−c)/8. Its expected weight is 1/42,
also recovering the tangent perimeter ball volume π²/42
after integrating T∈[0,1]. All Gram entries follow from
 E_Dir[a^i b^j c^k]=(1/2)_i(1/2)_j(1/2)_k/(3/2)_(i+j+k).
For the earlier basis (A,B,C) in its stated side orientation,

 G = [ [ 8/495,   −7/1430,    31/6435   ],
       [−7/1430,   1/165,   −107/72930  ],
       [31/6435, −107/72930,   599/415701] ].

The prior conservative bound B_* is exactly
596493808606/941096543, and already R=5 gives B_*/R⁵<1/2.
Put the true angular correction on 5δ<L≤10δ, and keep the
negative unit window on L≤δ. The multiplying polynomial
c_1 A+c_2 B+c_3 C has exact rational coefficients

 c_1=−250095852557393/5881853393750000,
 c_2=34333042937/367615837109375,
 c_3=8807380486241/61914246250000.

The checker independently confirms G c equals the required
R=5 band-scaled RHS and Σ|c_i|<1/2, so the retained weight is
strictly >1/2 throughout. All matching scope is unchanged:
centered ordinary exact symmetry through every order, the
one noncentered ordinary difference logarithm, and the two
specified mixed logarithms; no all-log equality for the latter.

Replay: python3 ht_mixed_K5_directional_rational_gram_20261222.py
