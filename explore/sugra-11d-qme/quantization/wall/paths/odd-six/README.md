# The reflection-odd term at six vectors

The [odd gauge calculation](../odd.md#fourteen-gauge-letters) reduces a reflection-odd skew cocycle of total degree twenty and derivative weight $40+h$ to six vectors and fourteen gauge letters. We prove the remaining class vanishes. The new feature in the [five-momentum argument](../vectors/README.md) is that a pair of quadratic insertions can survive. We keep only combinations of the cocycle equations for which this pair cancels.

## The point cochain

Write $E$ for the five first-jet directions. The gauge page is free over translations on
$$
       (\det E)\otimes\Lambda^3(\Lambda^3 E)
             =(\det E)^4\otimes\Lambda^3(\Lambda^2 E^*).
$$
The representation uses the exterior product of the five singleton paths and the three odd triple paths. After integration move every translation to the vectors. The first-jet representatives transform by the Jacobian and ordinary transport. The undifferentiated transport cancels in the integral by zero divergence. Thus the differential is point transport for divergence-free fields fixing the origin, with trivial nonlinear action on the displayed coefficient. The six-vector cochain $C$ uses $40+6-14=32$ vector derivatives.

At the point write $d_X$ for the differential, $\iota_Q$ for insertion and $\mathcal L_Q=d_X\iota_Q+\iota_Qd_X$. Invariant cocycles have zero insertion of any linear field. Indeed two linear insertions vanish by width $4+1+1<8$ before the remaining four horizontal strips. Invariance and Cartan's identity therefore kill insertions of commutators of linear fields, and the linear algebra is perfect. A linear and a quadratic insertion also give zero by width $4+1+2<8$.

Let $F(Q)=\iota_Q C$ for divergence-free quadratic fields $Q$. Every invariant five-cochain $P$ vanishes on one quadratic insertion by width $4+2<8$. We prove the existence of a common such $P$ with
$$
                         F(Q)=\mathcal L_Q P .
$$
This suffices since $C-d_XP$ is closed and has zero contractions with all linear and quadratic fields. These generate the Lie algebra by the [quadratic generation test](../README.md#the-three-terms-in-total-degree-twenty-one). No higher vector degree occurs on the odd gauge page since its gauge degree is at least fourteen. Removing the resulting total boundary therefore removes the whole reflection-odd term.

## Double insertions

Test each remaining argument on $u_i(e^{p_i(z)}-1)$, with momentum $p_i$ and polarization $u_i$ satisfying $p_i(u_i)=0$. For two quadratic insertions $Q,R$ let $v$ span the common kernel of the remaining four independent momenta. Then
$$
                (\iota_R\iota_Q C)(u_1,\ldots,u_4)
$$
at these momenta factors through $Q(v)\wedge R(v)$ in the exterior square of the vector space of polarizations. Here $Q(v)$ denotes evaluation of the quadratic polynomial field on $v$.

Indeed take coordinates with these momenta the first four covectors and $v$ the last coordinate vector. After removing the determinant power four in the gauge coefficient, the determinant weight still required is four. Under scaling of the fifth covector, the four momenta have weight zero, and the polarizations and six remaining upper indices of the gauge tensors have nonpositive weight. A quadratic has weight at most two, attained only on the monomial in the square of the last coordinate with transverse output. Thus only the transverse components of $Q(v)$ and $R(v)$ can enter. Alternation proves the assertion. This argument uses the divergence-free subspace, which is preserved by the scaling.

Now test the five ordinary fields at the identity momentum frame and take linear combinations of pairs $(Q,R)$ satisfying both
$$
 \sum [Q,R]=0,\qquad
 \sum Q(v)\wedge R(v)=0
     \quad\text{for }v=e_i,\ e_i-e_j\ (i<j),
$$
where $e_i$ are coordinate vectors and the same linear combination is understood in both sums. In the cocycle equation, bracketing two ordinary fields gives the momenta $p_i+p_j,p_i,p_j$ in the merged slot, in separate terms. Together with the three unmerged momenta their annihilator is respectively $e_i-e_j,e_j,e_i$. Each term is divergence-free. The double insertions therefore cancel. The first condition cancels the bracket of the quadratic fields. Consequently the necessary equations on the frame are
$$
                   \sum\big(\mathcal L_Q F(R)-\mathcal L_R F(Q)\big)=0,
$$
holding the inserted argument fixed in each Lie derivative. The [integer calculation](pairs.py) constructs 2105 linear combinations and verifies both conditions separately on each. In particular 405 of them consist of single commuting pairs.

## Frame calculation

For arbitrary independent momenta put $B$ equal to the matrix of their rows. The common prefactor is $(\det B)^4$. At the identity frame evaluate the five polarizations as $Bu_i$ and each of the three bivectors by applying $B$ to both vector slots. For $F$ also transform $R$ to $BR(B^{-1}z)$. These prescriptions follow from covariance. For $P$ every frame array with the required signs gives a polynomial cochain, of momentum degree $20+5+6=31$ and positive order in each argument. For $F$ the degree is $20+5+6+1-2=30$ and two factors of the determinant still remain after accounting for both inverse entries. A frame formula, when available on the open of independent momenta, determines the cochain by polynomiality.

Assign any of the four transverse coordinate vectors to each ordinary polarization. Assign three distinct basic bivectors in increasing order out of ten, so there are 120 choices. Use the [70 quadratics](../vectors/README.md#coordinates-on-five-momenta), with both terms of their diagonal correction retained. Permutations of the momenta act by the alternating sign, since the determinant power is even. The entries are alternating within each bivector and in the three bivectors. The [orbit calculation](check.cpp) gives 1047 coefficients for $P$, 72072 for $F$ and 1069 test rows before the quadratic arguments, including rows with negative stabilizers.

Use the [same frame differentiation](../vectors/README.md#differentiating-the-test) with determinant power four and six additional upper vector indices. Thus a matrix unit in row $i$ and column $j$ gives the scalar $4\delta_{ij}$ and replaces each upper label $j$ by $i$, and each lower label $i$ by $j$ with a minus sign. The input to the second differentiation includes the transformed arguments of the first. In treating a bracket with an ordinary exponential the subtracted constant contributes only a linear field, on which the tested cochains vanish.

## Ranks

All $1069\cdot2105=2250245$ equations have zero composition with the incoming matrix over the integers. The [replay](replay.log) gives
$$
    \operatorname{rank}(P\mapsto F)=1047,\qquad
    \operatorname{rank}(\text{equations})=71025=72072-1047 .
$$
Indeed 1047 coordinate rows detected by the incoming pivots are adjoined to the equations. Two sparse passes discard expensive rows. The third forms fixed linear combinations of all equations modulo the prime, substitutes the sparse pivots, and checks full rank of the remaining columns. The same equality holds at both primes 1009 and 1013. Each pivot gives a lower bound in characteristic zero, and the exact integer composition supplies the matching upper bound.

Run `bash replay.sh | cmp - replay.log` with Python 3 and a C++17 compiler.
