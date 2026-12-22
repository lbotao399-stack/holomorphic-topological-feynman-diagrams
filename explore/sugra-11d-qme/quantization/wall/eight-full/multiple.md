# Several four-form currents at determinant order eight

In the [orthogonal restriction](README.md#the-correction-to-the-primitive) write $a$ for the number of symmetric closed two-form currents $F$ and $b$ for the number of symmetric closed four-form currents. The latter are arbitrary, identified with divergence-free vectors $V$ by the fixed volume $\Omega$. Use positive jets for the vector ghosts $X$, unrestricted closed-form jets and the transport differential $d_X$. At vector degree $j$ the total derivative count is $40+j$ including two per two-form and four per four-form.

The following integrated cohomology groups vanish.

* In degree zero, every $(a,b)$ with $a+2b=10$ and $b>0$.
* Through degree two, $(a,b)=(5,2)$ and $(1,4)$.

The degree-two result for $(7,1)$ follows from the [point argument with a single four-form](../mixed/), as detailed below. We use ordinary polynomial jets everywhere in the conclusion.

## All scalar terms

Take the Euler derivative in one four-form slot by integrating off its vector $V$. The coefficient is a one-form modulo spatial gradients. A transport-invariant integrated operation thus gives a natural point two-form by exterior differentiation, since exterior differentiation kills gradients and commutes with Lie derivatives. Zero of this two-form suffices. Indeed the translation Koszul complex on the remaining form and vector slots is exact at exterior degree one for the spatial exterior differential by the [syzygy shift](../current.md#integration-and-gradient-shifts) (contraction degree four in dimension five). Thus the one-form is a gradient.

Under linear pullback the point two-form carries the determinant character $8-b$ in addition to the exterior pullback, counting the remaining $V$ as ordinary vector fields. Each four-form replaced by $\iota_V\Omega$ removes one determinant, including the Euler slot. Equivalently the Taylor derivatives on the remaining fields total $21$, and the dilation excess is
$$
                    21+2a-(b-1)-2=5(8-b).
$$
When $a>0$ take the dense rank-four [constant Darboux frame](../darboux.md). The horizontal space has dimension four. Vary the horizontal constant two-form freely, retaining the volume by a compensating vertical dilation. Its degree-$a$ types have paired rows $(a-i,a-i,i,i)$ with $0\le i\le\lfloor a/2\rfloor$. The horizontal tensor formed by these indices and by the derivative indices on the remaining $b-1$ vector slots must contain a shape with fourth row at least $8-b$. To see the determinant bound, one may use **arbitrary linear horizontal changes with vertical coordinate fixed**. The original natural two-form has the indicated general linear covariance by homogeneity. Moving the vector polarizations to the target side then adds only covariant factors, as do the two output indices. This argument thus imposes the horizontal determinant even for components involving the vertical direction.

For $b=1$ the fourth row of the paired shape is at most four, below seven. For $b=2$ one symmetric derivative strip can raise the fourth row at most to the previous third row, at most three, below six. For $b=3,4$ there are fewer than four strips, and the fourth row is at most $a=4,2$, respectively, below $5,4$. For $b=5$ there is no $F$ and one uses all five dimensions. Four symmetric derivative strips cannot supply a fifth row of length three. These exclusions hold before imposing divergence on the spectator vectors. By polynomiality the two-form vanishes everywhere.

## Point complexes for degree two

For $(5,2)$ or $(7,1)$ take the same Euler derivative off one $V$ and the two-term point resolution
$$
                    \Omega^0\xrightarrow{\partial}\Omega^1
$$
in degrees $-1,0$, with $\partial$ spatial differentiation. For $(1,4)$ take the Euler derivative off $F$ instead, leaving only one repeated field $V$. The coefficient of $F$ is a three-form under exterior pairing, taken modulo exact forms by the closed-input relation. Use
$$
      \Omega^0\xrightarrow{\partial}\Omega^1\xrightarrow{\partial}
      \Omega^2\xrightarrow{\partial}\Omega^3
$$
in degrees $-3$ through zero. The lower terms are exact at these weights by the translation argument just used, including the vector ghosts. These are the point complexes for vector fields fixing the origin, with ghosts including the linear fields, by the [Euler comparison](../mixed/#the-point-complex-and-its-supports). On the point complex the differential on spatial jets is the ordinary exterior derivative, differentiating also the ghosts. It commutes with the induced transport differential. It is enough to work before taking the final special-linear invariants by exactness at fixed weights.

For $(5,2)$ or $(7,1)$ work on the rank-four open for $F(0)$. The omitted rank-two support cannot contribute through degree two by the [normal Koszul argument](../mixed/#the-point-complex-and-its-supports). Its codimension is three and on the regular part the three spatial normal derivatives are independent, making the scalar-to-covector differential injective on the support row. The singular and rank-defective parts have codimension at least six. The spectator $V$ just adds jet variables.

For $(1,4)$ work where $V(0)$ is nonzero. The zero locus has codimension five. Where $dV(0)$ has rank five the same argument uses the five independent spatial covectors $dV^i$. The support-symbol complex with differential exterior multiplication by $\sum\xi_i dV^i$ is exact below exterior degree five. Descending in pole order gives exactness through degree two in the spatial resolution, so the row cannot contribute before total degree five. The remaining locus also imposes a nonzero determinant equation on a free traceless Jacobian, hence has codimension six and starts at total degree at least $6-3=3$.

## Straightening the repeated field

For $F$ use the [rank-four frame comparison](../isotropy.md#the-stabilizer-of-a-constant-form). For the repeated $V$ use the same comparison with constant frame vector $\partial_z$. Here the linear derivatives of the orbit map in positive orders are $X_{d+1}\mapsto \partial_z X_{d+1}$, onto all divergence-free Taylor vectors of order $d$. Integrate once in $z$ and correct the remaining $z$-independent divergence by an integral in one horizontal variable. The linear orbit map is onto all five constant variations by the same formula. A determinant-one frame matrix carrying $\partial_z$ to $V(0)$ is regular on each chart of a nonzero coordinate, by completing the vector to a basis and rescaling another column. The same count filtration as in the two-form case pairs the positive jets of $V$ with the complementary ghost derivatives. Transport of spectator tensors increases the count and leaves this comparison unchanged. In either frame all positive ghost and field orders are bounded by the Taylor grading and the number of linear ghosts by the cochain degree.

One can read the scaling conditions on the stabilizer complex by vertical dilation $z\mapsto s z$ of the reference coordinates. For clarity, the base de Rham contribution at nonzero dilation weight is contractible by its Euler field, as in the frame comparison. Equivalently use uniform dilation of the original coordinates followed by a determinant-one change to the reference frame. For constant $F$ a dilation by $s$ on all five coordinates is compensated on the right by $\operatorname{diag}(s^{-1}I_4,s^4)$, giving the vertical dilation by $s^5$. For the vector case use the same diagonal on the right along with multiplication of the repeated vector by $s^5$, restoring its reference value. The base scalings are uniform and preserve the coordinate opens. Local choices of the frame can be taken homogeneous. In the vector case take four complementary constant coordinate columns, rescaled by the inverse fourth root of the frame determinant, with finite sign or root averaging for descent. In this comparison the exterior output can be filtered by zero or one vertical index, since the stabilizer shears send $dz$ to a horizontal covector in the infinitesimal action.

For $(1,4)$ there are no other arguments beyond the stabilizer ghosts. Such ghosts are $z$-independent fields $H(y)+\psi(y)\partial_z$ with $H$ divergence-free. They have vertical weights zero and $-1$ respectively. For an output with $e$ vertical indices the determinant character is $8-b-1=3$, since exterior pairing with the Euler two-form uses one further determinant. The required stabilizer weight is $3+4+e$, with the four from the degree in $V$. This is impossible. For $(7,1)$ the two-form stabilizer is of the same kind with $H$ horizontal Hamiltonian. Again there are no other arguments, and the required weight $7+e$ is positive. This proves both vanishings.

## One spectator vector on the two-form frame

For $(5,2)$ the remaining argument $V$ has arbitrary divergence-free jets. Take $h$ Hamiltonian ghosts and $r$ vertical ghosts. Output a scalar or a covector with $e$ vertical indices. The determinant character is six by the same dilation calculation, now with $22+j$ Taylor derivatives on $F,V,X$ for a covector or $21+j$ for a scalar. The required vertical Taylor order on the horizontal part of $V$ is
$$
                           6+r+e.
$$
The vertical component with one more vertical derivative is the negative horizontal divergence of this horizontal part. Thus the independent input is precisely one arbitrary horizontal vector-valued function. It transforms by the usual vector bracket under horizontal Hamiltonians. Filter by vertical ghost count as in the [horizontal calculation](../isotropy.md#horizontal-calculation). The preserving differential is the Hamiltonian differential, with $r$ positive scalar slots from the vertical fields. At this stage a vertical output covector has trivial horizontal action, as does a scalar.

Take the Hamiltonian calculation relative to $\mathfrak{sp}_4$. Its nonlinear ghosts are functions of horizontal order at least three. The possible extra absolute contribution through degree three is the trivial-coefficient degree-three cohomology of $\mathfrak{sp}_4$ times degree zero. The latter has no invariant in the weights below, already by the absence of a pairing for a high power of a single momentum. This comparison follows by the filtration by nonlinear ghosts and complete reducibility in each finite weight.

Let $l=1$ for a horizontal covector output and $l=0$ for the other outputs. The total horizontal momentum degree, including the derivative extracting each Hamiltonian field, is
$$
 \begin{cases}
  22+h+r-(6+r)+h=16+2h &\text{horizontal covector},\\
  22+h+r-(7+r)+h=15+2h &\text{vertical covector},\\
  21+h+r-(6+r)+h=15+2h &\text{scalar}.
 \end{cases}
$$
The scalar calculation is needed through $h+r=3$ because of the shift. The covector needs only $h+r\le2$.

## Exact horizontal ranks

Use the horizontal symplectic pairing $[p,q]=q(Jp)$ where $Jp$ is the Hamiltonian vector of momentum $p$. The labels are the $h+r+1$ momenta, a covector $u$ for the polarization $Ju$ of the test vector, and $l$ more labels for the output test. The last $1+l$ labels have degree one each. Use all monomials in pairings of these labels with the indicated degrees, alternating the Hamiltonians and the vertical arguments separately. At the source there are at most five labels. The pairing monomials are independent before alternation, since every skew matrix of order at most five has rank at most four. They span by the symplectic invariant theorem. A signed orbit thus gives one basis vector unless its stabilizer reverses sign. At the target there can be six labels, with the single Pfaffian relation. Indeed the possible pairing matrices in that case are precisely the skew matrices of rank at most four, the hypersurface of the irreducible six-row Pfaffian. Irreducibility also follows since the locus is the image of a vector space and the Pfaffian has nonzero gradient at a rank-four point.

Here is the differential used for this basis. Insert a new Hamiltonian momentum $p$ first and alternate the result. For a polynomial $f$ write $f_j$ for replacing momentum $p_j$ by $p_j+p$. Write $v$ for the vector momentum label. Up to the common nonzero factor from alternation the answer is
$$
 \sum_{j\text{ Hamiltonian}} [p,p_j] f_j
  +2\sum_{j\text{ vertical}} [p,p_j] f_j
  +2[p,p_v]f_v-2[u,p]f_v|_{u=p}.
$$
Keep the Taylor cuts on both the new and old slots. The first term uses the Hamiltonian bracket and the second uses scalar transport. The last two terms use
$[Jp\exp(p\cdot y),Ju\exp(p_v\cdot y)]
 =([p,p_v]Ju-[u,p]Jp)\exp((p+p_v)\cdot y)$.
For the relative nonlinear ghosts the action on the output fibre vanishes. The bracket of two Hamiltonians occurs $h(h+1)/2$ times in the alternating formula, distributed equally over the $h$ original slots. Each module action occurs $h+1$ times. Moving the bracket output from the first to its original slot contributes the same sign as moving the second bracket input past the earlier Hamiltonians. This gives the displayed ratio also for orbit representatives before alternating. At $h=0$ the first sum is empty.

The [replay](multiple.py) reduces the columns modulo $1009$, eliminating the multiples of the target Pfaffian first. This gives rational lower bounds also after the quotient. Multiplication by that Pfaffian is injective in the polynomial ring, adds one occurrence of each label and twists each permutation by its sign. The allowed multiplier space therefore has the same dimension in both characteristics by signed orbits. The table lists the relative ranks.

| $l$ | $h$ | $r$ | Dimension | Incoming | Outgoing |
|---:|---:|---:|---:|---:|---:|
| 1 | 0 | 0 | 0 | 0 | 0 |
| 1 | 1 | 0 | 5 | 0 | 5 |
| 1 | 2 | 0 | 237 | 5 | 232 |
| 1 | 0 | 1 | 5 | 0 | 5 |
| 1 | 1 | 1 | 412 | 5 | 407 |
| 1 | 0 | 2 | 179 | 0 | 179 |
| 0 | 0 | 0 | 0 | 0 | 0 |
| 0 | 1 | 0 | 2 | 0 | 2 |
| 0 | 2 | 0 | 70 | 2 | 68 |
| 0 | 3 | 0 | 1191 | 68 | 1123 |
| 0 | 0 | 1 | 2 | 0 | 2 |
| 0 | 1 | 1 | 118 | 2 | 116 |
| 0 | 2 | 1 | 2597 | 116 | 2481 |
| 0 | 0 | 2 | 54 | 0 | 54 |
| 0 | 1 | 2 | 1888 | 54 | 1834 |
| 0 | 0 | 3 | 474 | 0 | 474 |

The two ranks exhaust every source. The square-zero identity proves the stated relative vanishings. Restoring the filtrations and the spatial resolution now proves the integrated vanishing for $(5,2)$. The polarization of the two four-form slots may be symmetrized afterward. Run `python3 -IB multiple.py | cmp - multiple.log` in this directory. The last column of the [receipt](multiple.log) additionally gives the rank of the target relations.
