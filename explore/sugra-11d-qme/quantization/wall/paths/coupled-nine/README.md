# Several fourth traces at determinant nine

Let $P$ be a pure transport cocycle with $s$ copies of the free two-form $D$, $r$ copies of the free closed four-form $C_4$, and $h$ vector arguments. Use $h+2s+4r=22$ and spatial weight $45+h$. Assume the [single-triple equation](../oriented.md#the-two-tangent-operators) with the other currents left intact. In detail, vary the fourth traces and integrate off the varied argument to obtain
$$
        \delta_4 P=\int\alpha\wedge\delta C_4,\qquad
        P=\frac1r\int\alpha\wedge C_4,\qquad
        \nabla\omega=\partial\alpha .                                 \tag{1}
$$
Here $\nabla$ is the point transport differential on forms and $\partial$ the spatial exterior derivative. The last equality uses the spinor input.

The following components are transport boundaries. The accompanying triple can also be removed after the full pair boundary is subtracted.

| $h$ | $(s,r)$ |
|---:|---|
| 2 | $(8,1),(6,2),(4,3),(2,4),(0,5)$ |
| 4 | $(7,1),(5,2),(3,3),(1,4)$ |

The case $(4,5,2)$ uses the [rank-four calculation](open.md) and [angular symmetries on the rank-two stratum](two.md). The case $(4,3,3)$ uses the [two active rows and the simple-pole argument](three.md). The case $(4,7,1)$ is [the single-mark calculation](../marked-nine/). At $(2,8,1)$ the [integrated argument](../spin-nine/contact.md#pure-currents) needs no spinor hypothesis. Its remaining triple vanishes in point cohomology by [rank-four scaling](../marked-scaling.md#point-assertion) with base weight $90+10v-10b>0$ for one exterior mark.

The [single-quintuple calculation](quintuple.md) removes the closed three-vector term for all four distributions of its remaining currents.

## Point tests needed for descent

Write $U$ for an exterior mark of rank $p$ at the origin, complementary to the spatial degree of the form being tested. There are $s$ two-forms and $t=r-1$ intact fourth traces in its coefficient. Use the fixed volume to write each fourth trace as $\iota_Y\Omega$. Thus $Y$ is an unrestricted divergence-free vector jet, including its constant term, and the $t$ slots are symmetric. Its action is the vector bracket since transport preserves $\Omega$. The determinant power after these substitutions is $9-t$. The only remaining covariant factors besides momentum rows and distinguished vector fields are $U$ and the potential polarizations of the two-forms.

For $h=2$ we need point cohomology in degrees one at $p=2,3$ and zero at $p=1$. For $h=4$ the corresponding tests are degree three at $p=2,3$, degree two at $p=1$ and degree zero or one on scalars, as explained below. A cohomology group is always taken at spatial weight $45+j$ at point vector degree $j$. Use the [relative complex](../seven-transport/#relative-representatives-and-the-contraction-equations), with the ordinary vector slots distinct from the unrestricted $Y$ slots. The additional linear-field class in degree three would require an invariant at degree zero. At $(s,t)=(1,3)$ four momenta with at most two further columns cannot supply the required fifth row six, excluding this as well.

For every $h=2$ case the degree-zero test at $p=1$ vanishes. A point invariant is natural for volume-preserving jets fixing the point. On the rank-four open set $D$ constant by [Darboux coordinates](../../darboux.md) when $s>0$. Before the $t$ unconstrained momentum strips the constant forms and exterior mark have width at most $s+1$. At $1\le t\le4$ this is less than $9-t$, and the claim follows by polynomiality.

## One vector and a single spectator fourth trace

At $(s,t)=(6,1)$ the [one-spectator argument](../marked-four-form.md#one-spectator) works unchanged in degrees zero and one. For clarity, codimension three gives injectivity on the rank-four open. The stabilizer comparison leaves $b=9+v$ vertical covariant indices on the four-form and the mark, for $v$ vertical ghosts. With no ghosts at least $45-12-4-5-9=15$ horizontal derivatives fall on the four-form. With one linear or quadratic ghost at least $46-12-4-5-2-10=13$ horizontal derivatives still fall there. Symplectic pairings can use at most one derivative on each exterior tensor and three on the ghost and its derivatives. The Hamiltonian and vertical generators in that argument therefore force vanishing.

## One vector and two spectator fourth traces

Here $(s,t)=(4,2)$ and the frame exponent is seven. Write $F(X)$ for the restriction to a quadratic $X$ in the space $Q$ of divergence-free quadratics. It obeys the [single-insertion compatibility](../seven-transport/#relative-representatives-and-the-contraction-equations) on the kernel of the bracket. The objective is $F(X)=\mathcal L_X T$ with symmetric $Y$ slots. The proof uses the [one-row differential](../pure-nine/#four-independent-momenta), including the one-form corrections at all four potential rows.

### Two constant slots

Put both $Y$ arguments equal to constants and take the four $D$ momenta as the first four frame rows. To reach seven lower fifth labels, all four potentials and the mark must carry label five, both constants must be horizontal, and $X$ must be a pure square $X=(z^5)^2 e_j$ with $1\le j\le4$. Test the two constants by horizontal basis vectors. First suppose their labels together with $j$ use at most two distinct directions. Choose two other horizontal labels $i,l$. The field
$$
              Z=z^i z^l e_l-\tfrac12(z^i)^2e_i
$$
commutes with $X$ and the two constants. In $\mathcal L_X F(Z)$ the shear $R_{j5}$ kills the inserted field and the horizontal vectors. Its action on any lower label $j$ of the mark repeats its fifth label. The potential corrections vanish. Thus only $\mathcal L_Z F(X)$ remains.

In this term the square gives diagonal $-\mu_i(\mu_i-1)/2$, where $\mu_i$ is seven minus the occurrence of $i$ in $U$. The mixed Hessian $R_{li}R_{ll}$ can only produce a mark containing $i$, and vanishes if it already contains $i$. Testing such marks first proves vanishing.

For three distinct labels permute them to take $j=3$ and constants $e_1,e_2$. By symmetry it now suffices to test the repeated constant $e_1+e_2$. Use
$$
               Z=z^4(z^1-z^2)e_1-\tfrac12(z^4)^2e_4.
$$
Again the fields commute with one another and with that constant. In the mixed Hessian $R_{14}(R_{11}-R_{12})$ the inner difference kills the constant. The outer unit can only introduce label four on the mark, so the same triangular proof applies. This proves zero on every pair of constants.

### Total order one

Let $A(X,L,c)=F(X)(L,c,-)$ for a traceless linear field $L$ and a constant $c$. In the equation on two constants all current actions on the preceding zero restriction drop out. Thus the alternating sum in $X,Y$ of
$$
                    A(Y,[X,c],c')+A(Y,[X,c'],c)
$$
factors through $[X,Y]$. Its solutions are the restrictions of the action on an array supported on vector orders $(2,0)$ and $(1,1)$, symmetrized. Indeed the [first rank test](single.cpp) has
$$
      70\cdot24\cdot5+160\binom62=10800
$$
coordinates, including the bracket value on two constants. The incoming space has dimension $70\cdot5+\binom{25}2=650$ from the two indicated types. The equations stacked with these independent incoming rows have full rank. This is an algebraic test on the field slots, so an equivariant linear section preserves the other polynomial symbols. Subtract the corresponding action. It leaves the value on two constants zero and removes total order one.

### A single constant

Now $A(X,c)=F(X)(c,-)$ has order at least two on the moving $Y$. Apply the [constant-slot proof](../eight-transport/descent.md#extending-the-single-distinguished-quadratic-in-1) with $Y$ as row five and the four two-forms as the other rows. The auxiliary linear-slot and bracket values account for action on $c$ and factorization through $[X,Y]$, respectively. The leading weight excluding the constant and the distinguished quadratic is $2\le d\le7$. At fifth order at least two the [second rank test](single.cpp) gives 116 independent incoming values and 280 Jacobi changes with joint rank 11320 for each $d$. Entries of order below two are fixed to zero. The equations and incoming rows split by order, so matching those zero entries requires no incoming change in these lower orders.

Ordered lifting gives
$$
                    A(X,c)=\mathcal L_X T_0(c)+T_1([X,c]),
$$
where only the five moving rows act in the first term. The orders of $Y$ in $T_0,T_1$ are at least three and two. These are polynomial arrays. The four potential polarizations and the exterior mark cost at most five inverse determinants and the linear slot at most one more. The two arrays give a symmetric primitive supported on one constant or one linear slot with no overlap. Its action kills the constant restriction. Thus both $Y$ orders in $F$ are at least one.

### The last action

Freeze the top Taylor order in one of the two $Y$ slots. Use the [ordered single test](../seven-transport/#removing-the-single-contraction) on the other $Y$ with the lower bound one on its momentum order. The fifth weight can be lowered by the frozen tensor but is at least zero since the quadratic adds at most one, and at most eight since the frozen field adds at most one upper label. The [last test](single.cpp) has joint rank 920 for each such weight, with no incoming values below weight two and four independent incoming values otherwise. Thus $F$ at this order is the action on an array of moving $Y$ order at least two. The [determinant pole test](../seven-transport/#removing-the-single-contraction) gives polynomiality. Its incidence space here has one vector row and four free potential pairs. The only possible pole is the ordinary determinant divisor and the one-form corrections use just one derivative. The gradient equations hold by polynomial extension.

Subtracting the full action lowers the frozen order of the remainder and preserves the positive order of the moving row. Descend through frozen order zero and symmetrize the two $Y$ slots. There is no lower-order condition on the resulting primitive since both slots are unrestricted jets. Generation by linear and quadratic fields proves the assertion.

## One vector and three or four spectator fourth traces

For $(s,t)=(2,3)$ five momenta remain. Take a $Y$ slot as row five. Its weight before adding the quadratic lies between $6-2-1=3$ and $6+2=8$. Thus the quadratic restriction has order at least one there. The preceding single test solves it, and the frame array of the primitive is polynomial by the same three inverse determinant bound. At $(s,t)=(0,4)$ the four momentum strips, two lower quadratic labels and the mark cannot supply the fifth row five. Thus the quadratic restriction vanishes.

## Four vectors and four fourth traces

Here $(s,t)=(1,3)$. The three unrestricted $Y$ slots and one potential give four ordinary momenta. In degree three take $p=2,3$ and restrict a cocycle to three quadratics. Use the [four-momentum test](../pure-nine/#two-and-three-insertions). The three $Y$ slots are symmetric, with all their Taylor orders allowed. At $p=2$ retain the covariant exterior pair with exponent six. At $p=3$ dualize the mark to an upper exterior pair with exponent five. The [rank calculation](replay.log) with the [corresponding frame signs](../pure-nine/frame.hpp) is

| Mark | Triple restriction | Two-quadratic primitive | Cubic-quadratic primitive | Exact shear rank | Incoming |
|---:|---:|---:|---:|---:|---:|
| 2 | 23128 | 108 | 3962 | 1177 | 2814 |
| 3 | 32196 | 162 | 5461 | 1728 | 3787 |

The integer shear ranks and the full stacked ranks at both primes give the two primitives. No extra positive vector occurs in them, so the cubic and quadratic placements are unambiguous. Their boundaries remove the triple restriction.

For the double restriction use the [five-row calculation](../seven-transport/nine-current.md#two-quadratic-insertions) with the remaining ordinary positive vector as the active row. The three $Y$ slots transform as vectors, and the $D$ slot has the one-form correction. The weight range before adding the two quadratics is $4\le d\le9$. The two primitive arrays have ordinary orders at least $6-1-1-2=2$ and $6-1-1-3=1$. The linear-slot calculation thus applies. The value factoring through a cubic bracket on the extra quadratic vanishes since only four rows remain and $3+1+1<6$. After extending the single distinguished quadratic, the two bracket tests force alternation on the cubic placements. The resulting primitive removes the double restriction.

Freeze one of the two remaining positive vector slots in the [single restriction](../seven-transport/nine-current.md#one-quadratic-insertion). Use the other as row five, with order at least three and $2\le d\le6+3+1=10$. The determinant pole argument applies with four vector rows and one potential. The constant-field test concerns only the two positive vector slots. The $Y$ and potential slots enter as spectators in its lowest-order equation. Alternation on the positive vectors and symmetrization on the $Y$ slots commute with the final equation, giving the desired primitive.

In degree two at $p=1$ the double restriction is saturated. All potentials and the mark must carry label five and both quadratics are distinct pure squares. Use the [commuting shear test](../seven-transport/five.md#the-two-contractions), choosing an unrestricted $Y$ row as the active horizontal index among the two unused output labels. The Jacobian of a quadratic acts trivially on the fixed mark at the point, and the diagonal magnitude is bounded below by $6\cdot5/2$. Indeed the horizontal mark count is zero. The double restriction vanishes. The single restriction now uses the remaining positive vector as row five with $4\le d\le9$. The primitive orders are at least $6-1-1=4$, so it extends and removes the restriction. At degrees zero and one for the scalar test, a possible quadratic and one potential give at most three lower labels besides four momentum strips, fewer than six.

## Spatial descent

For $h=2$ apply the degree-one result to $\partial\omega$. Write it as $\nabla\eta_3$ with $\eta_3$ a spatial three-form of vector degree zero. The degree-zero test with mark one gives $\partial\eta_3=0$. For $(h,s,r)=(4,1,4)$ the successive tests instead give
$$
           \partial\omega=\nabla\eta_3,\qquad
           \partial\eta_3=\nabla\eta_4,\qquad
           \partial\eta_4=\nabla\eta_5 .
$$
The degree-zero scalar space itself is empty by the four-row width count, so $\eta_5=0$. Spatial exactness below degree five follows from the [translation bound](../../current.md#integration-and-gradient-shifts), since the intact two-form and four-form factors already have total syzygy order $2s+4t\ge14$. Descending as in the [two-cut calculation](../marked-four-form.md#two-cuts) gives
$$
      \omega-\nabla\chi_2=\partial\lambda,\qquad
      \alpha-\nabla\lambda=\partial\chi_0,\qquad
      P=d_X\left(\frac1r\int\lambda\wedge C_4\right).
$$
Subtract the full pair boundary including the metric completion. The remaining triple is closed with the same spectator counts, so the test with $p=3$ removes it. This works with all variations of the primitive on its intact factors.

Run the [replay](replay.sh) for the [rank record](replay.log). The finite linear maps on the constant and first-order slots use the same scaled divergence-free monomials as the [eight-vector calculation](../eight-transport/brackets.hpp). The integer and modular rank conventions are those of the [four-momentum replay](../pure-nine/#replay).

The next [sourced doubleton equation](secondary.md#the-sourced-coefficient) has a degree-five transport test with six two-form currents. The [first polarization](low.md), [second polarization](two-current.md) and [third polarization](three-current.md) solve that test on the subcomplex with at most three differentiated currents. Their Taylor orders are unrestricted at the given weight. For all six currents, the [last two restrictions](unrestricted-last.md) are removable after the threefold restriction has been removed.
