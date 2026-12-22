# The one-form fourth-order current on triangular backgrounds

Use the [flat scalar-free equation](../../curvature-coupling/fourth-order/) at unit coupling and a calibrated third primitive satisfying the simultaneous derivative conditions. Write $R_4$ for the fourth residual. Let $x$ denote two planar coordinates, $y$ the three transverse ones and $\epsilon^2=0$. In any volume frame restrict the divergence-free vector ghost to

$$
 X=X_{(2)}(x)+X_{(3)}(y)+\epsilon f(y)Z(x).
$$

The vector fields in the two blocks are separately divergence free, $Z$ is any planar Hamiltonian vector field and $f$ is an arbitrary formal function. Allow sums of such perturbations. The potential $\gamma$ is arbitrary in all five variables, $F=\partial\gamma$.

**The component of $R_4$ with one field strength is exact on this entire restriction, with a field-strength primitive.** This holds for any closed twelve-input symbol of principal weight 35 with the same derivative and linear invariance conditions. In particular the type of current test that detects the third-order anomaly gives no fourth-order obstruction here.

The primitive is relative to the two block linear algebras. A linear shear is allowed as a marked argument. This does not determine an unrestricted eleven-input primitive satisfying all ten constant-form equations. The components with more forms and unrestricted mixed directions remain separate tests.

## The current

The differential preserving form count is $d_0 X=-X\cdot\partial X$, $d_0 F=-\mathcal L_XF$. Since the other term raises the count by two, the one-form part is $d_0$-closed. Integrate by parts in its unique potential. In the current convention with $D_a$ the total derivative and $s=d_0+X^aD_a$ on vector jets, this gives

$$
 R_4|_{w=1}=\int\gamma_a J^a,\qquad
 sJ^a-(D_bX^a)J^b=0,\qquad D_aJ^a=0 .
$$

The last equality is exact-shift invariance. The potential Euler derivative leaves eleven vector slots of Taylor order at least two. If $l$ is their total Taylor order, $2l-24-1=35$, so $l=30$. The covariant excess after the test covector is included is $30-11+1=20$. Thus the input character in the vector-field convention is $\det_5^{-4}$, restricting to $\det_2^{-4}\det_3^{-4}$.

Use relative cochains at the origin, omitting the block linear jets and taking invariants under the two special-linear groups. Transport cancels against $X^aD_a$. The ordinary vector slots have Taylor order at least two. On separated fields the two blocks commute. The quotient obtained by setting all mixed jets to zero is this separated complex. In its kernel through first order, exactly one jet contains a positive transverse derivative of the horizontal field. The part $f(0)Z$ belongs to the pure planar field. Hence the marked slot is $Z\otimes f$ with all planar orders allowed and $f(0)=0$. The action on it is

$$
 [X_{(2)},Z]\otimes f+Z\otimes X_{(3)}(f) .
$$

The action of the marked slot on an unmarked output drops out in this kernel. Its first derivative need not vanish before that projection. The same triangular decomposition holds for total derivatives. A transverse derivative on a pure planar jet can create a mark. Once a mark is present that term drops out by $\epsilon^2=0$.

## Two planar calculations

In each of these two complexes write $A_i$ for the planar cochains with output in exterior degree $i$ of the planar tangent space, for $0\le i\le2$. The planar Euler weight is $r=8-i$. The transverse cochains $B_i$ have transverse exterior output of degree $i$ and weight $12-i$. On the marked piece count the marked slot only in the arity of $A_i$, keeping its function as a coefficient in $B_i$. The two factors separate since the two block actions commute. The scalar complex is $A_0\otimes B_0$. The current complex is

$$
 (A_1\otimes B_0)\oplus(A_0\otimes B_1).
$$

For the [planar ranks](marks.py) a vector of Taylor order $h+1$ is represented by a Hamiltonian monomial $x_1^{h+2-i}x_2^i$ of charge $h+2-2i$. Use $h\ge1$ for ordinary slots and $h\ge-1$ for the marked one. Bracketing labels $(h,i),(t,j)$ gives coefficient $(h+2)j-(t+2)i$ and label $(h+t,i+j-1)$, retaining the mark. Use the exterior boundary with the bracket first, sorting the mark last. At charge zero for scalar outputs and one for tangent outputs divide by lowering from two charges higher. The lowering columns are independent in each computation. Thus the quotient matrices give rational rank lower bounds by reduction at the two primes in the [log](verify.log).

| Mark | $r$ | First arity | Dimensions | Outgoing chain ranks |
|---|---:|---:|---|---|
| absent | 6 | 2 | 1,1 | 0,1 |
| absent | 7 | 2 | 1,4,4,1 | 0,1,3,1 |
| absent | 8 | 3 | 4,5,1 | 0,4,1 |
| present | 6 | 2 | 1,6,14,9,1 | 0,1,5,8,1 |
| present | 7 | 2 | 2,18,43,36,11,1 | 0,2,16,26,10,1 |
| present | 8 | 2 | 1,13,32,35,18,3 | 0,1,12,20,15,3 |

The adjacent ranks leave only one class each at marked $r=6,7$, both in degree four. The Euler characteristics force equality. In particular the separated current is acyclic. A marked current of arity eleven can survive only in

$$
 H^4(A_1)\otimes H^7(B_0).
$$

For divergence, the planar map $A_2\to A_1$ is the Hamiltonian curl of a scalar. Dualize using $\partial_{x_1}$ from charge one to zero. Differentiate each slot, dropping ordinary quadratic Hamiltonians and marked constants. This commutes with lowering. The omitted quadratic terms in commuting with the bracket sum to linear actions and disappear in coinvariants. In degree four, stack this derivative modulo the incoming scalar boundaries with the outgoing current boundary. Its rank is 17, exceeding the outgoing rank 16. Thus curl induces an isomorphism on the two surviving lines.

## The transverse calculation

Let $q$ count ordinary transverse fields and $s\ge1$ the order of the marked function. In this paragraph $s$ is an integer. The ordinary Euler degrees $h$ sum to $12-s$. A Taylor-order $h+1$ vector jet has character of the symmetric covariants of that order tensored with the vector, minus symmetric covariants of order $h$ by divergence. Take exterior powers of the repeated orders. The required highest weight on the ordinary input chains is $(s-4,-4,-4)$. Indeed the marked function has the symmetric covariant character of degree $s$. [Weyl alternation](transverse.py) gives

| $s$ | $q=6$ | $q=7$ | $q=8$ |
|---:|---:|---:|---:|
| 1 | 997 | 1123 | 650 |
| 2 | 804 | 679 | 276 |
| 3 | 446 | 248 | 61 |
| 4 | 154 | 55 | 7 |
| 5 | 33 | 4 | 0 |
| 6 | 3 | 0 | 0 |
| Total | 2437 | 2109 | 994 |

For the [two matrices](trank.cpp), use divided powers $u_i p_i(y)^{h_i+1}/(h_i+1)!$ with $p_i(u_i)=0$, and $p_f(y)^s/s!$ on the function. Each source cochain uses four determinants on covectors and one pairing per vector polarization. Each $p_i$ occurs $h_i+1$ times and $p_f$ occurs $s$ times. Alternate within equal orders and use the exterior sign for sorting a profile. Nonzero modular minors select the cochains by evaluation. All tests lift to characteristic zero by using an oriented cross product to choose transverse polarizations over the integers.

For two ordinary slots use the single divided power of order $h_i+h_j+1$ evaluated with the following momentum and polarization, then extract the stated coefficient in $t$,

$$
 p_i+t p_j,\qquad
 t p_j(u_i)u_j-p_i(u_j)u_i,\qquad [t^{h_j+1}].
$$

The binomial formula gives precisely the two terms in the vector bracket. For the action on the marked function, replace its momentum by $p_i+t p_f$ at order $h_i+s$, and apply $p_f(u_i)[t^{s-1}]$. Place the bracket first with sign $(-1)^{i+j}$ for positions starting at zero and sort. This includes the arrows between different function orders.

The two runs use primes 127 and 257, different input tests and two implementations of modular multiplication. At 127 each product is folded by replacing $128a+b$ with $a+b$, $0\le b<128$. An extra fold every third multiplication keeps the largest pre-product factor below 390, the other at most 126. Each signed summand is below 509, and the accumulator is folded every 64 terms. The 257 computation uses 32-bit remainder. The largest elimination sum is bounded by $3000\cdot257^2<2^{31}$. Both runs check the entire successive product after solving on the middle evaluation pivots. The ranks at each prime imply

$$
 \dim H^7(B_0)\le 2109-1333-776=0 .
$$

## Returning to field strengths

Divergence commutes with the relative differential by the cancellation of the two first-derivative terms and the zero divergence of the ghost. In each planar calculation the sequence

$$
 0\longrightarrow A_2\longrightarrow A_1
   \longrightarrow \operatorname{im}(\operatorname{div}_x)\longrightarrow0
$$

is exact. Indeed, in each slot the planar momentum module is the ideal starting in degree three for an ordinary Hamiltonian, degree one for a marked one. At two or more slots total momentum has depth two by the independent-slot Koszul argument. Below two slots the determinant-four isotype in these three terms is absent. Thus the divergence kernel is the curl image, with injective curl. The isomorphism on cohomology above makes the planar divergence image acyclic.

The image of total divergence is the sum of $\operatorname{im}(\operatorname{div}_x)\otimes B_0$ and $A_0\otimes\operatorname{im}(\operatorname{div}_y)$. Their intersection is the tensor product of the images. Each of the three complexes is acyclic by the planar calculation. Therefore the divergence-free currents have the same cohomology as all currents. In degree eleven this is zero on both the separated quotient and the kernel with one mark. One can first solve on the separated terms and then correct the remainder in the kernel.

For an actual field-strength primitive, write a divergence-free primitive current $C^a$ of vector arity ten as $C^a=D_bW^{ab}$, $W^{ab}=-W^{ba}$. Here the same momentum argument applies in both blocks. Each transverse jet slot is torsion free over its momentum ring. For a vector coefficient, wedging with its momentum embeds the transverse quotient into a free module, and the marked function gives the positive momentum ideal. On independent slots each such embedding raises positive Koszul homology index by one on its cokernel, since a free slot annihilates higher homology. Thus at least three transverse slots give full depth. With fewer slots, at most one of the four transverse determinants can use the test covector, so the other three cannot be formed. Combine the two block Koszul complexes and take the exterior and invariant summands. To lift through the mixed filtration, extend the separated bivector using pure jets, subtract its full divergence, and solve in the one-mark kernel. The residual stays divergence free since total derivatives commute. Finally

$$
 \int\gamma_a C^a=\tfrac12\int F_{ab}W^{ab}.
$$

These operations give a primitive in the restricted fields. They do not require a choice of numerical coefficients for the nine-input third primitive.

Run `sh replay.sh | cmp - verify.log` with Python 3 and Clang C++17.
