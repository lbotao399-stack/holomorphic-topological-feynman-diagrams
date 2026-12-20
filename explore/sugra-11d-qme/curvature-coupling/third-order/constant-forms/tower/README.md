# Cohomology of the constant two-form equations

There is a finite answer to the question of how the [successive polynomial lifts](../tate.md#6-all-successive-polynomial-lifts) interact with the nonlinear differential. One extra absolute cohomology group appears.

Work over characteristic zero, with the strict field strengths of $E=E(5|10)$ at unit coupling. The same dimensions hold at any fixed nonzero coupling by rescaling and extension of scalars. Use invariant, graded-symmetric, translation-invariant polynomial symbols modulo total momentum, with the field and polarization conventions of the [constant two-form operators](../endpoint.md#operators). Let $A$ denote this integrated complex with differential $Q$. Let $B\subset A$ be the joint kernel of the ten $D_f$. Here these are linear equations, with no additional requirement of vanishing on constant arguments or first-order vector jets. In particular $B$ is a subcomplex because $D_f$ anticommutes with $Q$. The cochain degree is arity and the subscript is principal weight.

**Theorem.** For $n\ge8$ and integers $D\ge2$ there are isomorphisms
$$
\begin{aligned}
 H^n(B)_{5D}
   &\simeq H^{n+5}(E)_{5D-10}\oplus H^{n+2}(E)_{5D-5},\\
 H^n(A)_{5D}
   &\simeq H^{n+5}(E)_{5D-10}\oplus H^n(E)_{5D}.
\end{aligned}                                                     \tag{1}
$$
On these decompositions inclusion sends $(u,v)$ to $(u,0)$, with a common choice of orientation of the first summands. On the right the groups are ordinary absolute continuous jet cohomology, including constant and linear fields.

For the two-loop problem the obstruction to finding a Ward-invariant local primitive has groups $H^{15}(E)_{15}$ and $H^{12}(E)_{20}$. Only the former enters the unrestricted strict boundary problem for a Ward-invariant cocycle. In particular two strict cocycles obeying these linear equations are cohomologous as strict integrated symbols **if and only if** their entire ordinary degree-fifteen classes agree. The [calibrated detector](../../README.md#comparison-with-the-graph) tests one functional on that first group. The [two minors](../../uniqueness/brackets/) give dimension one for the first group. For the graph and the mixed bracket the [constant-vector theorem](translation.md) removes the second group from the primitive question as well.

We prove the formulas below for $n\ge9$. The [borderline calculation](eight.md) handles $n=8$, including the exceptional weights fifteen and forty. The proof uses direct sums of chains. It avoids applying a contraction exponential to a formal infinite sequence of cochain lifts.

## 1. The finite-chain replacement

Let $W$ denote the covector space of dimension five. Write $C_\ell$ for chains of length $\ell$ in the suspended conventions, with vector tests odd and closed two-form tests even. Work with polynomial vector fields and forms, using the algebraic direct sum over Taylor orders. At fixed length and principal weight these are finite-dimensional and dual to the usual continuous cochains. Denote the chain differential, transposed from $Q$, by $\partial$. For a test $z$, let $m_z$ be graded-symmetric multiplication by it and put
$$
 L_z=[\partial,m_z].
$$
All operator brackets here use field parity. The single-test differential vanishes. Thus $L_z$ is the sum of the operations bracketing $z$ into one test. For the constant two-form variable $x\in\Lambda^2 W$ its action is the test-side constant two-form action. For the translations $t_i$ in an ordered basis of $W^*$ the action $L_{t_i}$ is minus the total derivative on tests.

The dual of the integrated symbols at fixed length and weight is the joint translation kernel in $C_\ell$, taking special-linear invariants. Indeed the dual of quotient by total derivatives is that kernel, and reductivity allows invariants on either side. The [balanced module resolution](../tate.md#3-weight-and-depth-tools) identifies this quotient with the wave-symbol model in the degrees used. Keep the full translation kernel at small lengths.

First use chains in this kernel with polynomial coefficients in $x$. At $x$-degree $s\ge0$ set
$$
 d=\ell-s,\qquad w+s=5D-10,
$$
where $d$ is homological degree and $w$ the principal weight of the chain in $C_\ell$. Take special-linear invariants. The differential is $\partial+L_x$. On this kernel the two terms anticommute and square to zero. The homology in degree $n$ is dual to $H^n(B)_{5D}$.

Here are the details of the last assertion. Filter by increasing $\ell$, so that the first differential is $L_x$. At fixed $\ell$ this is the dual of the negative half of the [two-sided complex](../tate.md#1-the-coefficient-complex), with position $-1-s$ corresponding to $x$-degree $s$. The determinant twist is trivial for the special-linear group. The weight $w=5D-10-s$ includes exactly the shift for the ten actions and the $s$ further operator variables. Use the differential pairing of symmetric powers, so that differentiation of an operator variable is dual to polynomial multiplication.

At $s>0$, on the two diagonals $d=n,n+1$, the first homology vanishes by [uniform descent](../uniform.md). Indeed its starting arity is $\ell-(1+s)=d-1\ge8$. At $s=0$ the quotient of the cochain term at $-1$ by the incoming image identifies with the joint kernel at zero by the determinant map. This uses vanishing at $-1$ and at zero for $\ell=n-1,n,n+1$. At the smallest possible length eight the case at $-1$ has starting arity seven and index one, among the proved cases. Thus the dual joint kernel is represented at $s=0$ by applying the transpose of the product of all ten operators. This intertwines the remaining differential because ten is even.

There is no convergence issue in this reduction. In a finite chain cycle remove its terms at the largest positive $s$ by the horizontal exactness just proved, and descend until $s=0$. For a boundary lying at zero, apply the same removal to its primitive, using the diagonal $n+1$. The primitive left at zero lies in the horizontal kernel. This proves the assertion with its map to the integrated problem.

## 2. Restoring translations

Introduce five odd exterior generators $\tau_i$ transforming as the dual basis of the $t_i$. Use the full $C_\ell$ in place of its translation kernel. At exterior degree $j$ set
$$
 d=\ell-s-j,\qquad w+s+2j=5D-10 .
$$
Write $v=v(x)=*(x\wedge x)/2$ and $v=\sum_i v^i t_i$. On these chains use the differential
$$
 \mathcal D=\partial+L_x+\sum_i \tau_i L_{t_i}
                         +\sum_i v^i\partial_{\tau_i}.             \tag{2}
$$
For the signs, $[L_x,m_x]=2m_v$ by the polarized odd-odd bracket, and $[L_x,m_v]=0$. The identity for $\partial^2$ gives $L_x^2=-L_v$. The last two terms of (2) square together to $L_v$, and all remaining mixed commutators vanish. This also fixes the sign of the Koszul contraction independently of the choice of basis.

The inclusion of the first complex, at $j=0$, induces an isomorphism on degree-$n$ homology. Filter by $\ell-s$ to begin with $\sum_i\tau_i L_{t_i}$. This is the transposed momentum Koszul complex. In lengths at least five it has no homology in positive exterior degrees, by the [momentum vanishing lemma](../../uniqueness/README.md#a-momentum-vanishing-lemma) using the unrestricted vector module. The top cochain exterior product in that lemma is identified with scalars by the volume, reversing exterior degree on the dual. In the degrees $n-1,n,n+1$ all lengths here are at least eight. The filtration in each total degree has only six possible steps. The same proof works for the integrated complex $A$ by using $s=0$, omitting both terms involving $x$, and using $w+2j=5D$.

Put $R=\sum_i \tau_i m_{t_i}$. It is even, nilpotent and preserves both degrees. Direct conjugation gives
$$
 e^{-R}\mathcal D e^R
     =\partial+L_x+m_v+\sum_i v^i\partial_{\tau_i}.                \tag{3}
$$
Indeed the commutators with $R$ of the first and last terms of (2) are $-\sum_i\tau_i L_{t_i}$ and $m_v$, respectively. All higher commutators vanish. In the complex for $A$ only $\partial$ remains. The special-linear action on the homology of $C_\ell$ is trivial, since each linear Lie action is the commutator of $\partial$ and multiplication by a linear field. Consequently only $j=0,5$ survive in the invariant homology for $A$. These give the second line of (1).

## 3. The punctured auxiliary space

Regard (3) as a complex of free quasi-coherent sheaves on the ten-dimensional space of $x$. To keep a sheaf complex before selecting polynomial weight, use the auxiliary homological degree
$$
 h=\ell+w+j=d+5D-10 .
$$
The differential lowers $h$ by one and preserves the total principal character $w+s+2j$. Polynomial degree $s$ here means the character of scalar multiplication on functions and is allowed to be signed in localizations. Čech cohomological degree $a$ subtracts $a$ from total homological degree. All Čech filtrations below have bounded range. Infinite coefficient spaces are direct sums, and localization and cohomology on finite affine covers commute with their filtered unions.

We show that the punctured space has zero invariant hyperhomology in degrees $d\ge9$ at this character. Away from $v=0$ multiplication by a suitable $\tau_i/v^i$ contracts (3). The remaining nonzero $x$ form the orbit $Y$ of decomposable two-forms. Write $P\subset W$ for the plane of $x$, and $N=W/P$.

### Local restriction to the orbit

On a chart where a fixed two-by-two minor is nonzero, the five equations $v^i$ reduce by a basis change to three regular parameters and two zeros. Indeed skew block elimination leaves the three entries of a transverse skew block. Two independent relations are given by the contractions of $x$ with the two chosen coordinate vectors, since $x(v,-)=0$. On $Y$ these two exterior directions span $P$.

Split the exterior generators accordingly. Take the homology of $\sum v^i\partial_{\tau_i}$ first. This is justified by filtering by $h-j$, since this term preserves that index, the other terms lower it by one and $0\le j\le5$. More explicitly, in the three regular directions the map setting the regular parameters and the corresponding three exterior variables to zero is a chain map to the specialized complex. It is a quasi-isomorphism by this bounded filtration using only the number of regular exterior variables in the index. Thus the answer locally is the homology of $\partial+L_x$ on the orbit tensored with the exterior powers of the two surviving directions.

For gluing, filter the homology sheaves by the least exterior degree in their restriction to $Y$. On $Y$ the differential in (3) preserves exterior degree. In an adapted basis split the original complex by the number of zero-relation exterior variables. In each portion, restriction followed by retention of regular exterior degree zero is the isomorphism just proved. Thus a class of least degree $j$ has in that degree exactly its coefficient in the $j$th exterior power of $P$. This identifies the associated graded intrinsically, regardless of the complementary directions chosen. Multiplication by every $v^i$ is homotopic to zero by $\tau_i$, so the sheaves are supported on the reduced orbit.

### The chain differential at fixed decomposable form

On $Y$, filter by increasing chain length. The leading differential is $L_x$. At $x=dp\wedge dq$ its single-letter homology is the algebra of planar Hamiltonian vector fields including planar translations. For completeness, on a closed two-form the map is the volume dual of wedging with $x$. Its images are exactly the fields valued in the transverse directions and divergence-free there. Take a transverse primitive of their contraction with the transverse volume and apply the full exterior derivative. In the other direction a closed form with no two-transverse component admits a primitive with only planar components, by eliminating the transverse part with the polynomial Poincaré lemma. Realize this primitive by contracting a vector with $x$ and correct the divergence of the vector in a transverse coordinate. This applies to the constant form slots too, because here $x$ is an independent auxiliary variable and all constant fields remain among the chains. The kernel on vectors has planar components Hamiltonian and independent of transverse coordinates, with transverse part in the stated image.

The planar vector fields form an actual Lie subalgebra. Their chain complex with its bracket differential includes into the specialized complex and induces the isomorphism after $L_x$ homology. In each local moving frame this is a quasi-isomorphism. One may eliminate the largest length of a cycle in the mapping cone successively, since the chains have finite support in length. The resulting filtration by length is intrinsic. Its graded action for the block diagonal group is the planar one.

### Degree bound

For a planar chain of length $\ell$ write $r$ for the sum of Taylor order minus one. Its auxiliary degree including the residual exterior factors is $\ell+2r+j$. To contribute in base degree $a$ it must satisfy
$$
 \ell+2r+j=d+5D-10+a .                                      \tag{4}
$$
The orbit stabilizer in the special-linear group has reductive part $SL(P)\times SL(N)$ and additive radical $\operatorname{Hom}(N,P)$. As in the [equivariant weight test](../tate.md#3-weight-and-depth-tools), invariant base cohomology in degree $a$ requires a matching character after tensoring by $\Lambda^a\operatorname{Hom}(P,N)$. This follows by computing derived stabilizer invariants with the polynomial de Rham resolution of the additive radical. Here the whole orbit is homogeneous, since the determinant on the plane can be compensated in its complement.

To read the principal character, compensate its action on the base point by assigning weights $1/2,-1/3$ on the covector spaces $P,N$. Indeed polynomial functions on $x$ have degree one while $x$ itself has base weight $-1$, cancelled by the two plane factors. A vector of Taylor order $k$ in the plane has weight $2k-2+(k-1)/2$. A plane exterior direction has weight $2+1/2$. The radical cochains contribute $-5a/6$. Therefore
$$
 \frac52(r+j)-\frac56a=5D-10,\qquad
 r=2D-4-j+a/3,\qquad \ell=d+D-2+j+a/3 .                    \tag{5}
$$
But there are at most two translations, three linear planar fields and four quadratic planar Hamiltonian vector fields. All these tests are odd. The remaining positive orders beyond quadratic each cost at least two units of $r$. Hence
$$
 \ell\le 5+(r+2+4)/2=D+6+a/6-j/2 .
$$
This contradicts (5) for $d\ge9$. The argument uses only upper bounds on the planar chain groups. It also shows finiteness at each auxiliary degree of the filtered homology on $Y$. This proves the required punctured vanishing.

## 4. Origin and the two surviving rows

By the localization sequence, homology supported at the origin maps isomorphically to the global homology in degree $n\ge9$ at the selected character on invariants. Indeed the degrees needed on the punctured space are $n,n+1$. In the supported Čech complex each free module contributes only in cohomological degree ten, with all ten coordinate exponents strictly negative. This follows by separating monomials according to their negative set. Thus take (3) on this Laurent module and subtract ten from homological degree.

Only here perform the further conjugation involving $m_x$, multiplication of the chains by the universal constant two-form test. It is even and preserves total degrees. Each multiplication increases the total exponent of $x$ by one, so both exponentials are finite on every element of the Laurent module. Since $[L_x,m_x]=2m_v$,
$$
 e^{-m_x}\partial e^{m_x}=\partial+L_x+m_v .
$$
Conjugating (3) by $e^{m_x}$ on the left therefore leaves $\partial+\sum v^i\partial_{\tau_i}$, the tensor sum of independent complexes.

At Laurent degree $s=-10-c$, $c\ge0$, the exterior complex is dual by residue and exterior volume to the polynomial Koszul complex on the five quadrics in degree $c$ and exterior degree $5-j$. The [three-row computation](../../../weight-ten/README.md#the-three-translation-rows) applies directly. Its polynomial homology consists of the coordinate ring of the cone in exterior degree zero, the module with shapes $(b+1,b)$ in exterior degree one, and the coordinate ring multiplied by the cycle $\kappa$ of polynomial degree one in exterior degree two. The coordinate ring in degree $b$ has shape $(b,b)$. The special-linear action on the ordinary chain homology is trivial by Cartan's formula. Thus only the invariant parts of the exterior homology can survive. These are the scalar in the ring and the scalar multiple of $\kappa$. They give precisely

| $j$ | $c$ | $d=\ell+c-j$ | $w=5D+c-2j$ |
|---:|---:|---:|---:|
| 5 | 0 | $\ell-5$ | $5D-10$ |
| 3 | 1 | $\ell-2$ | $5D-5$ |

Taking homology over the field and then dualizing gives the first line of (1). Both groups on the right have finite dimension in their displayed bidegrees.

## 5. The map that forgets the linear equations

We check the map before dualizing. Let $\lambda$ be a translation-kernel cycle of length $n$ at principal weight $5D$. In Section 1 the map dual to inclusion applies the product of the ten test-side actions to $\lambda$. We may choose the sign of the determinant identification so this product is in increasing order from left to right. Let $L_i$ be those ten actions and $x_i$ the corresponding coordinates of $x$.

Use the augmented Čech complex for supports, with homogeneous Čech degree $|I|$ indexed by subsets $I\subset\{1,\ldots,10\}$. Its differential is the Čech coboundary plus $(-1)^{|I|}\mathcal D$ on each component. For $J$ the complement of $I$, put $L_J$ in increasing product order. The following finite supported cycle has the required image in the global complex at $I=\varnothing$.
$$
 Z_I=(-1)^{|I|(|I|+1)/2+\sum_{i\in I}i}
           \frac{L_J\lambda}{\prod_{i\in I}x_i}.
$$
Indeed $\partial$ and all translations kill the numerators. On their common translation kernel the $L_i$ anticommute and square to zero. For $i\in I$ the sign from ordering $L_i L_J$ counts the members of $J$ before $i$, while the Čech sign counts the members of $I$ before $i$. The displayed exponents make the two terms cancel. At the full subset the sign is positive.

After passing to Laurent coefficients and the two conjugations the representative is
$$
 \frac{e^{-R}\lambda}{x_1\cdots x_{10}}.
$$
Every term of positive $x$-degree in the second exponential annihilates this Laurent vector. Thus only $c=0$ in Section 4 is reached, and only the degree-five exterior term of $e^{-R}\lambda$ contributes. This is exactly the term used in computing the integrated complex $A$ in Section 2. The induced map on homology therefore keeps that common summand with unit coefficient and is zero on the other one. This proves the inclusion formula in cohomology.

In particular, at $n=10,D=5$ the obstruction for a primitive which may violate the Ward equations lies entirely in the first summand. The second summand measures the kernel of forgetting the equations. This separates the two issues without requiring the symmetric cochain lifts to terminate. It does not assume a choice of representative satisfying stronger derivative conditions, and does not compare density or potential extensions off the strict field-strength locus.

## Exact replay

The [arithmetic check](check.py) represents translation multiplications and their five Koszul generators on an exterior algebra. One additional exterior variable realizes an odd operator whose square is $-L_v$. This checks (2) and the signs in (3) on 2,048 exterior monomials. The replay also checks all 5,120 Čech cancellations and exhausts the planar arity bounds through $d=40,D=100$. The [receipt](check.json) records the nearest gap as the tuple of gap, $d,D,j,a,r$, required length and maximal length. The general inequalities in (4)–(5) do not use this finite range.

~~~sh
python3 -B check.py | cmp - check.json
~~~
