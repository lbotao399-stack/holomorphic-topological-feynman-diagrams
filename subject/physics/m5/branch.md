# Linear tensor coupling and the ADE anomaly

Use the [free holomorphic M5 fields](M5_HEAT.md) on $\mathbb C^3$. For an odd two-form $B$ and an even half-density doublet $\phi$, a linear current has the form
$$
 h_\beta+h_\psi=\int\beta\wedge B+\int\epsilon(\phi,\psi).
$$
Here $\epsilon$ is the alternating doublet pairing, $\beta$ a one-form and $\psi$ a half-density doublet. The linear differential pairs the jet of the top form $W$ with $\partial B$. On $\partial B=0$, $\beta$ is taken modulo exact one-forms. At total momentum $p+q$ retain $(p+q)\wedge\beta$. This is faithful on polynomial symbols modulo exact forms by Koszul exactness for the three independent entries of $p+q$.

## Nine possible coefficients

Consider a local, translation-invariant two-input current, odd before suspension, equivariant for the tangent linear group with its half-density cover and the spin $SL_2$. As in the [wave bracket](ward/REVIEW.md#bulk-bracket), the polarizations are vector fields $X$ with coefficients $x,y$, currents $A,A'$ and odd one-forms $O$ with coefficients $\ell\otimes u,m\otimes v$. Let $p,q$ be their momenta, respectively. In a tangent volume $\Omega$ identify $\ell\wedge m$ with the vector $\ell\times m$ satisfying $\iota_{\ell\times m}\Omega=\ell\wedge m$. Write $\det(p,q,m)$ for the volume coefficient of $p\wedge q\wedge m$.

With $x_0$ vector slots and $o$ odd slots, Euler covariance requires degree $1+x_0+o/2$ in the momenta for $\beta$, or $3/2+x_0+o/2$ for $\psi$. This uses Euler shifts $-1,0,-1/2$ on $X,A,O$ and $1,3/2$ on the outputs. The columns of [branch.py](branch.py) in order are

| Inputs | Output | Allowed columns |
|---|---|---|
| $AA'$ | $(p+q)\times\beta$ | $\operatorname{tr}(AA')\,p\times q$ |
| $XX$ | $(p+q)\times\beta$ | $p\times q$ times $p(x)q(y),\,p(y)q(x),\,p(x)p(y)+q(x)q(y)$ |
| $XO$ | $\psi$ | $\det(p,q,m)v$ times $p(x),\,q(x)$ |
| $AO$ | $\psi$ | $\det(p,q,m)Av$ |
| $OO$ | $(p+q)\times\beta$ | $\epsilon(u,v)\det(p-q,\ell,m)\,p\times q$ and $\epsilon(u,v)(p+q)\times\big(\ell\det(p,q,m)+m\det(p,q,\ell)\big)$ |

Indeed a vector must contract a covector unless it enters a determinant of three vectors, which are unavailable. Two momenta alone cannot make a volume. For $XX$ the free one-form is $q$ modulo $p+q$ and the remaining scalar must be symmetric under exchange. For $XO$ a nonzero volume uses $p,q,m$. For $OO$ pair the two doublets, choose one free covector and put the other three covectors into a determinant. Modulo $p+q$ the free covector is $q,\ell$ or $m$. Antisymmetry of the tensor multiplying $\epsilon(u,v)$ leaves the displayed two possibilities. A single spin current has no invariant linear functional, so $XA$ is absent.

The coefficient map has rank nine on the two-momentum frame. Apply the Chevalley–Eilenberg differential with the induced action on linear Hamiltonians, $R_X,R_A,-R_O$ in the [six-slot notation](M5_HEAT.md). For each cyclic order of homogeneous inputs $g,h,j$, its summand is
$$
 (-1)^{|g||j|}\left(
 (-1)^{|g|}R_g L_2(h,j)-L_2([g,h],j)\right)
$$
on the closed fields, with $|g|$ the parity. The three momenta are independent because the matter leg absorbs their sum. Testing the coordinate frame therefore determines the polynomial identity by covariance and density. On 702 triples the matrix of 1,728 components has rank eight. Its [exact kernel](branch.log) is
$$
 (2,-1,0,0,1,0,2,1,1)^{\mathsf T}.
$$
This proves uniqueness up to overall coefficient and terms vanishing on closed fields in this linear, two-input problem. The [independent calculation](M5_GS.md) gives the one-form representative, the linear correction $L_3$ off shell and both relative signs.

## One internal line

For the normalized integer kernel vector just displayed, the local tree contact $\{L_2,L_2\}/2$ has two channels. They are $\beta\wedge\partial\beta'$ and the doublet pairing on mixed inputs, with the graded signs in [the three pair partitions](M5_GS.md). Denote by $n=c_2(E)$ the normal second Chern class. A product of four waves uses $\Delta=\det(p_0,p_1,p_2)$, where $p_i$ labels the incoming momentum at slot $i$. On the even part the tree gives $-2\Delta$ times the polarization of $n^2$. At four identical diagonal currents with eigenvalues $1,-1$ it gives $-48\Delta$.

The first lifted column of [the independent frame](ward/frame.in) is **exactly** $-8$ times the tree on all 1,021 components of spin weight zero. The remaining weights vanish by invariance. Of these components, 141 receive just the two-form channel, 32 just the doublet channel and 24 both. Reversing the mixed sign gives the [nonzero differential](m5_gs.log) $16$. On the [scaled coplanar cycle](CYCLES.md) the bare tree gives $4$ while the four-gon is zero.

## Tensor-branch charges

[Ohmori–Shimizu–Tachikawa–Yonekura (1.2)–(1.7), (2.11)–(2.14)](https://arxiv.org/abs/1408.5572v2) give the physical Bianchi identity $dH_i=\rho_i(c_2(L)-c_2(R))$ for tensor field strengths $H_i$. Here $\rho$ is the Weyl vector in the physical Cartan metric, and $L,R$ are the two spin factors of the unbroken normal rotation group. The square of their difference is $p_2(N)=n^2$ on the [twisted normal bundle](inflow.md). The physical Green–Schwarz term is $\langle\rho,\rho\rangle n^2/2$. In the [heat convention](../NORMALIZATION.md) the cubic momentum factor is $(2\pi i)^{-3}$ and a loop carries $\hbar$. Consequently the **squared coefficient** multiplying the bare tree must be
$$
 -\frac{\hbar}{4(2\pi i)^3}\langle\rho,\rho\rangle .
$$
This matching uses the physical descent law. The four-current test is insensitive to the field sign. The [separate source calculation](M5_TRANSFER.md) fixes the ratio of the linear coefficient to the field conversion using unit angular flux, with an [independent check](radial.md) from the projected Bianchi equation. A linear vertex at order $\hbar^{1/2}$ gives precisely this loop order in the square. Its inclusion cannot change the four-gon. In a connected graph of quadratic and linear vertices a linear vertex precludes a loop. With cotangent gauging, each additional gauge vertex supplies at most one additional internal edge.

For $Q_5$ branes in the ordered chamber, the charges and their norm are
$$
 \rho_i=\frac{Q_5+1-2i}{2},\qquad
 \sum_{\substack{1\le i\le Q_5\\\text{brane charges}}}\rho_i=0,\qquad
 \langle\rho,\rho\rangle=
 \sum_{\substack{1\le i\le Q_5\\\text{orthonormal brane metric}}}
 \frac{(Q_5+1-2i)^2}{4}=\frac{Q_5^3-Q_5}{12}.
$$
The centre is uncharged. With $r_G$ the rank, $d_G$ the dimension and $h_G^\vee$ the dual Coxeter number of a simple ADE algebra $G$, (2.13) gives $12\langle\rho,\rho\rangle=h_G^\vee d_G$. Thus the two cycle pairings for the interacting theory are
$$
 \left(r_G+h_G^\vee d_G,\ -\frac{h_G^\vee d_G}{12}\right).
$$
For $D_N$ the squared length is the sum of the squares from $0$ to $N-1$ in the orthonormal root coordinates. For the exceptional types solve the Cartan system with all Dynkin labels one. Substitution in the [chiral reduction](inflow.md#chiral-reduction) at equal transverse weights gives the last column.

| Algebra | $\langle\rho,\rho\rangle$ | $c_L=r_G+48\langle\rho,\rho\rangle$ |
|---|---:|---:|
| $A_{Q_5-1}$ | $(Q_5^3-Q_5)/12$ | $4Q_5^3-3Q_5-1$ |
| $D_N$ | $N(N-1)(2N-1)/6$ | $N+8N(N-1)(2N-1)$ |
| $E_6$ | $78$ | $3750$ |
| $E_7$ | $399/2$ | $9583$ |
| $E_8$ | $620$ | $29768$ |

[Exact replay](branch.log) includes the Cartan inverses and the polynomial tests at arbitrary rank.
