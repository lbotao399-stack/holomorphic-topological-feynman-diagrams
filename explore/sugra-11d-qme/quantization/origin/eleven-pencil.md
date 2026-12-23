# Eleventh order on the invertible three-space pencils

At $T=19$ the image of the global group $H^{31}_{f=0}(E(5|10))_{95}$ on the invertible three-space pencils has **dimension at most five**. All remaining tests are simple torsion in the spectral parameter. Their data are

| Normal index $R$ | Nonlinear vector count $h$ | Frame degree $a$ | Plane degree $n$ | Plane weight | Spectrum $N$ |
|---:|---:|---:|---:|---:|---|
| 4 | 2 | 0 | 12 | 30 | 2, 3 |
| 5 | 2 | 3 | 11 | 28 | 2 |
| 8 | 3 | 10 | 9 | 22 | 2, 3 |

Here $N=2,3$ mean spectra $(1,1,-2)$ and $(2,1,-3)$ up to scale and permutation. All five classes exist independently on the open. The first two have **no frame insertion**. Their normal tests use the same semisimple cycles as [order seven](two-cycles.md#the-normal-chains) with a different plane cohomology class. This calculation concerns the global-image bound; it does not assign values to the physical residual.

## Degree and generic exclusions

Use [the uniform bound](eight-pencil.md#the-normal-projection-at-arbitrary-weight) with cutoff $5T+50$. Index zero vanishes, and the remaining chart indices obey
$$
                 1\le R\le9,\qquad n=6+2R-a-h,\qquad
                         w_{\rm plane}=2(19-R).
$$
At $h=0$ any nonzero generic image would have a first index $R=1$ by [the scalar multiplicity bound](scalar-multiplicity.md). Here the plane weight is thirty-six, with [zero cohomology through degree eight](../planar-chains.md). Hence all scalar coefficients vanish. Exterior degree zero embeds in the free cochains, so there is no scalar torsion.

For $R=1,2,3$ allow all plane degrees in the indicated range, even if the plane cohomology is unknown. At $R=4,5,8$ retain degrees $12,11,9$ respectively by [the higher plane ranks](../planar-chains.md) and [the weight-twenty-two ranks](../../further-twist/coherence/translations/area.md). Each relative group has dimension one. The absolute groups three degrees higher, when in range, are detected by the [planar frame operation](toric.md#two-consequences-of-the-moving-frame) since the relative groups in those degrees and four degrees below the retained ones vanish. The other weights $26,24,20$ have zero cohomology by the same calculations.

The [enumeration](eleven-pencil.py) uses $a$ a subset sum of $3,5,7,9$ and the presence of a charge-zero word with $h+1$ distinct exterior letters in $\ker H$. A pair of nonzero opposite charges costs at least $2(N-2)$, so beyond $N=R+2$ only diagonal words occur. It leaves
$$
\begin{array}{c|cccccc}
 R&1&2&3&4&5&8\\ \hline
 h&1&1,2&1,2&2&2&1,3,4,5 .
\end{array}
$$
At $h=1$ two distinct diagonal indices require $R\ge3$. At the remaining indices $3,8$ the [one-vector bound](cyclic-leading.md#one-exterior-ghost) at a first nonzero term requires $T\ge24,25$ respectively. By [the transverse section](cyclic-leading.md#a-transverse-section-for-the-incoming-rank) this excludes the entire $h=1$ image, including torsion. Every entry with $h\ge2$ has $\binom{h+2}2>R$, excluding the generic image there too.

## Local elementary divisors

The relevant incoming map is from exterior degree $h$ to $h+1$ on $\ker H$ in [the cyclic normal complex](resonances.md#torsion-and-the-special-ranks). The [modular checks](eleven-pencil.log) give the full generic incoming rank on all the remaining charts except the five in the table. At $N=2$ in these full-rank cases, the charge-zero bracket rank suffices by [nilpotent triangularity](doubles.md#the-remaining-ranks). At $R=4$ use the [known simple elementary divisors](doubles.md#the-remaining-ranks) for $N=2,3$. At the other three points the incoming ranks are
$$
\begin{array}{c|c|c|r|r|r}
 R&h&N&\text{generic}&\bmod v&\bmod v^2\\ \hline
 5&2&2&70&69&139\\
 8&3&2&1393&1392&2785\\
 8&3&3&1301&1300&2601
\end{array}
$$
Here $v$ is the quadratic block invariant at the collision and the ordered spectral parameter otherwise. Modulo $v^2$ the ranks count both coefficient spaces. We give both sides of the rank proof.

At the special point write $j$ for exterior degree and $\ell$ for total length. For $N=2$ let $q$ be the highest charge on the cochains, using $(b-a)/2$ on a letter of Hamiltonian $P^aQ^b$. For $N=3$ take $q=0$. The grade $q+\ell-j$ is preserved, since the bracket raises length and the nilpotent linear term raises charge. Denote by $d_j$ the dimension at a fixed grade and by $b_j$ the rank to the following degree there. At $N=2$ the highest dimension at charge $q\ge0$ is the multiplicity at $q$ minus that at $q+1$ in the given length. The [calculation](eleven-pencil.py) gives
$$
\begin{array}{c|c|c|c|rrr|rr}
 R&h&N&\text{grade}& d_h&d_{h+1}&d_{h+2}& b_{h-1}\ge&b_{h+2}\ge\\ \hline
 5&2&2&1&3&5&1&0&0\\
 8&3&2&1&19&31&17&4&2\\
 8&3&3&0&71&96&48&17&7
\end{array}
$$
The outer ranks use reduction modulo $1009$, stacking the raising action above the differential at the collision. In each case the computed raising rank equals its full characteristic-zero rank. The cohomology dimension in degree $h+1$ of this grade is at least
$$
                  d_{h+1}-d_h-d_{h+2}+b_{h-1}+b_{h+2}\ge1 .
$$
The outgoing maps in degree $h+1$ retain their generic ranks $13,315,300$ respectively, and the generic cohomology in this degree vanishes. Thus the incoming rank drops by at least one.

For the reverse bounds use the actual differential and its first jet in $v$, reducing at $1009$. At a distinct root apply the same doubled map as [at order ten](ten-pencil.md#the-torsion-calculation). At a double root use the kernel of $E_++vE_-$ on the [equivariant coefficient module](doubles.md#equivariant-coefficients-at-the-collision). In a fixed length and charge compute highest vectors by eliminating $E_+$ on the source and target. The columns found dependent give free coordinates on its kernel. The calculation verifies the full row rank at every nonnegative charge in both spaces. Hence these coordinate choices lift over the rationals with denominators prime to $1009$.

For a highest vector $x$ of charge $q>0$ use the lift
$$
                     x-v\,\frac{E_-^2x}{2(2q-1)}
                                   \pmod {v^2}
$$
and take $x$ itself at $q=0$. Indeed $E_+E_-^2x=2(2q-1)E_-x$ and the weight-zero highest vectors are trivial representations. The lifted basis and the projection to the same free coordinates on the target are isomorphisms on the respective kernels modulo $v^2$ because their reductions are isomorphisms. This calculation keeps charge $-1$ for the first corrections to charge-one vectors. For the normal differential $A+vB$ the two output coefficients on the lift are therefore the free coordinates of
$$
               Ax,\qquad Bx-\frac{A E_-^2x}{2(2q-1)},
$$
with the second summand omitted for $q=0$. The action matrices from [the normal routines](doubles.py) read the coefficients containing the first occupied exterior letter. Divide each input column by the weight times occupation of that first label to set its read coefficient to one. This makes the lowering action composable on the same coordinates. Elimination respects charge plus length plus twice the parameter power at the collision, and length plus parameter power at a distinct resonance.

The resulting rank lower bounds are the last two columns of the first table of ranks. For each chart, with generic rank $b$, the loss from $pb$ modulo $v^p$ is $\sum_i\min(p,e_i)$ for the positive elementary exponents $e_i$. The special loss is at least one by the graded calculation and the loss at $p=2$ is at most one. This proves the exact ranks and a single elementary divisor of exponent one at all three points. The torsion in this cokernel equals that in the cohomology since the next image is a submodule of a free module.

## Gluing and independent classes

Apply the [ordered interpolation](resonances.md#gluing-on-the-ordered-curve) and [double-root descent](doubles.md#descent-across-the-double-root) in the preceding total degree thirty. Its index-zero plane degree is at most five. At positive index the generic filtration by $(R,m)$ is finite by $R\le20$ from the two plane translations, and changes of diagonal representative are units on every associated quotient. Thus regular interpolation of pole parts and finitely many jets gives the same surjective difference maps. The chart tests detect the entire image. There is one unordered spectrum up to scale for each of $N=2,3$; the finite choices of ordering and determinant normalization act transitively above it. The frame in degree ten has only the product of primitives of degrees three and seven. This gives the upper bound five.

For independence on the open let $\gamma$ represent the indicated local torsion class in exterior degree $h+1$ of $\ker H$. Write $\beta$ for the relative planar class in the indicated degree $n$ and let $b$ now denote the plane constant. At $R=5,8$ the product of the plane curvature $p_2$ with $\beta$ is relative exact since relative degree $n+4$ vanishes. Choose $\rho$ with $d\rho=p_2\beta$. Use the [block transgressions](generic.md#index-zero) with $d\eta_3=p_2$ and $d\eta_7=0$ modulo $b$. After the shift residue take the following representatives in the negative Laurent row:
$$
 \begin{array}{c|l}
 R & \text{representative}\\ \hline
 4 & \beta\,\gamma/b\\
 5 & (\eta_3\beta-\rho)\,\gamma/b\\
 8 & \eta_7(\eta_3\beta-\rho)\,\gamma/b .
 \end{array}
$$
They are closed there since all remaining differential terms have a factor $b$. Forgetting $b$ support and reducing modulo $b$, the pure frame coefficient reads $\beta\,\delta\gamma$ up to sign. The transgressions can be taken with curvature corrections in powers of $b^2$ by the block Chern polynomials. In any case contraction on a frame term lowers its group degree. The $\rho$ correction has smaller frame degree. Applying $H$ gives $2R\,\beta\gamma$ up to that sign. The relative plane classes inject in the absolute plane by the vanishing in degree $n-4$. The three displayed tests are thus detected in their respective factors. They vanish on the generic overlap and extend with zero on complementary charts by the same descent as [the two exceptional cycles](two-cycles.md#passage-to-the-supported-jet-complex). This constructs five independent classes on the open, without asserting their extension across singular pencils.

Run `python3 -IB eleven-pencil.py | cmp - eleven-pencil.log` here for the [enumeration and rank checks](eleven-pencil.log).
