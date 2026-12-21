# Lifting the scalar to the full Ward space

Use the unit coupling, the scaling in [the scalar equation](separate.md) and the positive eleven-input space $S^{11}_{35}$ of [the relative comparison](../STRONG.md). The map taking a Ward symbol to its [four-plane scalar](README.md#ward-equations-on-the-restricted-interaction) is **onto the full 223-dimensional space**. The [tenfold products](../endpoint.md) have scalar image of dimension exactly $222$.

For the particular $L_{11}$ in [eleventh.json](eleventh.json), write $C$ here for a lift **including** the factor $1024\cdot24^3\pi^{10}$. Thus the term added to the unit-coupling action is $-\lambda\hbar^2 C/(1024\cdot24^3\pi^{10})$. The strict cochain
$$
 QC-1024\cdot24^3\pi^{10}R_4
$$
vanishes on all conserving momenta of rank at most four and arbitrary allowed polarizations. No rank-five identity is claimed.

## An evaluation killing all products

Take the first two hard momenta $p=e^0$, $q=e^1$ and the last hard momentum $r=-p-q$ at zero soft scale. Use eight other momenta, four equal to $t e^2$ and four to $t e^3$, and shift the last hard momentum to $r-4t(e^2+e^3)$. Write $E(L)$ for the value of a scalar $L$ at $t=1$. Scaling the last two axes gives value $t^{16}E(L)$ for every $t$. In particular the [direct integer calculation](lift.log) gives
$$
 E(L_{11})=-72/35 .
$$

For the four mixed constant forms $e^4\wedge e^j$, $0\le j<4$, put their operators on the left in the tenfold product. On four tangent vectors and seven ordinary forms the four operators must turn the vectors into ordinary forms. Each contributes $e^j(u)$ at the chosen vector and their sum over assignments gives the ordered determinant. This follows from $-\iota_u(e^4\wedge e^j)=e^j(u)e^4$ and the odd permutation signs. The product of the remaining six tangent operators is therefore evaluated on eleven ordinary forms.

The term of degree sixteen in $t$ uses only the first form jet at all eight soft slots. Indeed every slot has at least two powers of its own potential momentum. The constant-form action on a first form jet gives a linear vector, discarded in the positive complex. Among the six remaining operators take $f=e^0\wedge e^1$ first on the tests. It also kills all three hard ordinary forms at $t=0$ since $f\wedge p=f\wedge q=f\wedge r=0$. Consequently $E$ vanishes on the whole product image.

## A nonzero puncture contribution

By the [fixed-length exact sequence](../endpoint.md#computing-the-missing-dimensions), the puncture image at length eleven consists of the two degree-eight normal invariants on the planar three-input line. Choose a preimage $C_*$ of the class with normal polynomial $(\operatorname{tr}M^2)^4$ on that line. We show directly that $E$ is nonzero on its scalar. This step is necessary because a puncture evaluation retains two translations whereas a balanced symbol retains five.

Use the [fixed-length polynomial differential](../STRONG.md#the-two-filtrations) before taking the top translation coefficient. Specialize the constant form to $f$, so the quadratic contraction is zero. Fix all eight first form jets to be normal. For plane covectors $a$ take the planar Hamiltonian vector $u_a$ determined by $\iota_{u_a} f=a$. Keep the first two hard tests $u_p,u_q$ at momenta $p,q$. For the third use momentum $r+z$ with $z$ normal, so total momentum is $z$. Choose a planar vector $h$ with $r(h)=1$ and put $\ell=\iota_h f$, giving $r\wedge\ell=f$.

Translation on the eight first form jets gives discarded constants. The action of $f$ vanishes on those jets and on the first two hard tests. In a moving frame on the third slot, its action on tests has the arrows
$$
 \begin{aligned}
 u_r &\longmapsto (r+z)\wedge z,\\
 (r+z)\wedge n &\longmapsto (f\wedge z\wedge n)^\sharp,\\
 v-z(v)h &\longmapsto z(v)(r+z)\wedge\ell,\\
 (r+z)\wedge\ell &\longmapsto 0 .
 \end{aligned}
$$
Here $n$ is a normal covector and $v$ a normal vector. The second output is already transverse and has zero pairing with $z$. The frame consists of $u_r$, the three corrected normal vectors and the four form polarizations from $n,\ell$. Thus the action vanishes at $z=0$, and its three linear coefficients in this frame are the three maps obtained by taking $z=e^2,e^3,e^4$ in the coefficients of the arrows.

Denote the translation letters by $\tau^i$. Take the $\tau^0\tau^1$ coefficient with the other three letters retained. On the displayed tests the transport term is exterior multiplication by $\pm\sum_{\substack{2\le i\le4\\\text{normal axes}}}z_i\tau^i$, where $z_i$ is the coefficient of $e^i$. In the cocycle equation, take the terms linear in $z_i$. No derivative of the cocycle coefficients occurs since both parts of the differential vanish at zero. For each subset of normal letters containing $i$ this identifies the coefficient with $i$ omitted with the coefficient retaining $i$ evaluated after the $i$th linear map, up to the exterior sign. Now use all three equations successively. Starting at $u_r$ these maps give
$$
 u_r\longmapsto r\wedge e^2
 \longmapsto (f\wedge e^3\wedge e^2)^\sharp
 \longmapsto \pm r\wedge\ell .
$$
Hence the puncture response on three planar Hamiltonians equals, up to sign, the balanced response on $u_p,u_q,r\wedge\ell$ with the same eight first form jets.

For the eight jets take four copies of $e^2\otimes(e^2\wedge e^4)$ and four of $e^3\otimes(e^3\wedge e^4)$. These are precisely the leading coefficients of the soft tests. The planar scalar on three Hamiltonians is the ninth power of their first two momenta's area, here one. The normal matrix of the two types with coefficients $x,y$ is
$$
 M=-x(e_3)\otimes e^2+y(e_2)\otimes e^3,\qquad
 (\operatorname{tr}M^2)^4=16x^4y^4,\qquad
 \operatorname{tr}M^3=0 .
$$
The coefficient on eight individually labeled jets is $16(4!)^2=9216$. On the balanced side the [exceptional-form formula](README.md#ward-equations-on-the-restricted-interaction) gives the soft scalar because $f(u_p,u_q)=1$. Thus $E$ is nonzero on the scalar of $C_*$. Only nonvanishing is needed, independently of the orientation of the translation comparison.

## The 222 product columns

Each entry of [lift.json](lift.json) specifies an eleven-form seed. The first three rows $(i,j,k)$ mean the volume coefficients of
$$
 F_i\wedge F_j\wedge p_k .
$$
The last five rows $(i,j,k,l)$ mean the volume coefficients of
$$
 F_i\wedge p_l\wedge p_k\wedge p_j .
$$
Multiply the eight coefficients and sum over all $11!$ simultaneous permutations. A momentum indicates a derivative on its own field. Each form occurs once, each label occurs at least twice, and the potential momentum degree is $29$. This gives positive principal weight $2(29-11)-11=25$. The ordered tenfold product therefore belongs to $S^{11}_{35}$, by the balanced anticommutator and the [product calculation](../endpoint.md#fixed-positive-length).

Here is the scalar computation for those products. Following the four mixed operators, introduce six exterior variables $\theta_A$ in lexicographic order for the tangent basis forms $f_A=e^i\wedge e^j$, $0\le i<j<4$. On an ordinary slot of momentum $p$, the term using two tangent actions replaces the potential by
$$
 \beta(p)=-\frac12
 \sum_{\substack{A,B\\\text{tangent basis forms}}}
 \theta_A\theta_B\,\iota_{(f_A\wedge p\wedge e^4)^\sharp} f_B
 \pmod{p} .
$$
The factor is the two-letter antisymmetrization. Indeed the six operators anticommute on the balanced seed, so one may average their signed product over all orders. The interleavings between slots cancel the global factorial, leaving the factorial of each occupied slot in the denominator. With only form slots in the seed each occupied slot receives an even number of actions. Each of the first three volume coefficients needs one changed slot, since two ordinary forms share $e^4$. Thus exactly three slots receive two actions each, one in each pair.

For three momenta $p,q,r$ the coefficient of the ordered product of the six exterior variables in $\beta(p)\otimes\beta(q)\otimes\beta(r)$ is
$$
 -q\otimes r\otimes p-r\otimes p\otimes q
$$
modulo the respective momentum lines. The [exterior calculation](lift.py) evaluates the three coordinate momenta $e^0,e^1,e^2$ directly. This suffices by covariance on independent triples. Under a change of basis $T$ the three inverse volume contractions contribute three determinants, canceled by $\det(\Lambda^2 T)=(\det T)^3$ on the six exterior variables. The resulting wedged identity extends polynomially.

The two choices in a doubled coefficient give the four-dimensional determinant with ordered rows $p_i,p_j,p_k,\beta(p_j)-\beta(p_i)$. Each single coefficient gives the determinant with rows $p_i,p_j,p_k,p_l$. Hence one sums over the two cyclic orders of the first three rows, inserting in each fourth position the difference $p_i-p_j$ of the **next** pair. The three minus signs from reversing the differences cancel the minus in the exterior calculation. The full symmetrization remains unchanged.

The [rank replay](lift.log) uses the $222$ configurations generated by [rank_four.py](rank_four.py) with arity eleven and seeds $1100$ through $1321$. On the $222$ product columns it finds
$$
 \det(\text{evaluation matrix})\equiv91\pmod{127}.
$$
The rational rank is therefore at least $222$. Since the scalar space has dimension $223$ and $E$ kills all products but is nonzero, these columns span exactly $\ker E$.

## Choice of the lift and the remaining equation

Divide $C_*$ by the soft value of its own scalar, giving a symbol with soft value one. Multiply this symbol by $-72/35$ and subtract its scalar from $L_{11}$. The difference lies in $\ker E$. Solve for its coefficients in the $222$ columns by inverting the same evaluation matrix over the rationals. Add those multiples of the tenfold products to the scaled puncture preimage. This gives a strict lift $C$ of the required scalar. The construction uses existence of a puncture preimage. A list of all coefficients of that preimage is not computed here.

On a four-plane, counts one, three and five of the residual vanish by the [fifth-direction count](README.md#restriction-to-a-four-plane). At count seven the same count allows only tangent vectors and ordinary forms. The [scalar identity](separate.md) kills that part. The forward Ward systems at counts nine and eleven need only four and two independent active momenta respectively. The [full-column-rank specializations](ward_twelve.log) already use coordinate momenta inside this four-plane. Spectators supply balance, so the systems give zero on a dense open and then everywhere by polynomiality. This applies for arbitrary polarizations.

More precisely, replace each transverse vector by contraction of its own momentum with a free bivector and each two-form by the wedge of its momentum with a free potential. Eliminate the last momentum by balance. Each free polynomial coefficient of the remaining residual vanishes on the rank-at-most-four locus of a generic five-by-eleven momentum matrix. It therefore belongs to the ideal of its five-rowed minors, by primality of the generic determinantal ideal. This does not supply a Ward-compatible division or solve the unrestricted equation. The [puncture comparison](kernel.md) further reduces this remainder to a product with zero four-plane restriction.

## Replay

Run here with Python, python-flint and Clang.

```sh
python3 -IB lift.py | cmp - lift.log
```

The [integer evaluator](lift.cpp) splits each symmetrized determinant product into two groups of four determinants with either two or three shared slots. Ordering the shared slots and distributing and permuting the two private groups counts every permutation once. The maximum number of assignments before internal permutations is $11\cdot10\cdot9\binom84=69300$. Centered entries have absolute value at most $63$. The pair products fit in signed sixteen bits, and both $120\cdot63^4$ and $69300\cdot63^2$ fit in signed thirty-two bits.
