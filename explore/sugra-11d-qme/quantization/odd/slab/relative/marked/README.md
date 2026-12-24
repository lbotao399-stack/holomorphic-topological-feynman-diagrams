# The last relative symbol as a marked vector

Assume the [quadratic coefficient](../) has been reduced to relative degree at most one. The [joint bracket and gradient](bracket/) prove exactness modulo the closed pure-vector change. The preceding reduction to this degree still requires the complementary polarizations at degree two.

## Identification

Use the two potential momenta $p_\pm=-Q/2\pm k$, with $Q$ the sum of vector momenta. A symbol of relative degree at most one has the form
$$
                 T(k,u,v)+B(u,v).
$$
Here $T$ is alternating by the leading gradient conditions and exchange symmetry, and $B$ is symmetric. The degree-one part after substituting $u=k-Q/2$ gives $B(k,v)=T(k,Q,v)/2$. The two sides have opposite symmetries in $k,v$, hence both vanish.

The three-index alternating coefficient $T$ is therefore a Koszul cycle for contraction by $Q$. The [translation bound](../../../../wall/current.md#integration-and-gradient-shifts) on its $h$ strict vector slots gives exactness at exterior degrees three through five, since the common weight $5h+20$ exceeds $5+5h$. Thus $T$ is contraction by $Q$ of a four-index alternating coefficient, unique modulo contraction of a five-index coefficient. Now
$$
              p_+\wedge u\wedge p_-\wedge v
                  =-Q\wedge k\wedge u\wedge v .
$$
Consequently the entire subcomplex is identified with integrated coefficients linear in a marked even divergence-free vector $Y$, via
$$
                   \iota_Y\Omega=F\wedge F/2
$$
for the fixed volume $\Omega$. Indeed the mixed coefficient of the right side on two forms is their wedge. The five-index relation is precisely closure of the four-form at momentum $-Q$. The marked jet is free subject only to divergence and integration by parts. The same argument holds with positive instead of strict vector orders. The identification intertwines the differential, since the Lie action preserves the volume.

The [character calculation](dimensions.py) uses exterior powers on the strict vector slots as in the [higher degrees](../). Write $a_i$ for vector derivative order minus one. The four-index symbol has $\sum_{i\in\text{vector slots}}a_i=16$ and the five-index relation has sum fifteen. The order-nineteen grid applies through $h=10$ by the same lower exponent bound. The dimensions are
$$
\begin{array}{c|rrr}
 h&\text{four indices}&\text{five indices}&\text{difference}\\ \hline
 7&57262&8331&48931\\
 8&465380&55495&409885\\
 9&2031343&197563&1833780
\end{array}
$$

## The residual test after pure-vector changes

Let $\mathfrak s$ be the divergence-free formal vector fields in five variables. Use ordinary polynomial cochains with $p$ odd vector ghosts $X$ and $m$ commuting marked vectors $Y$. Write $W$ for the sum of Taylor orders minus one per slot, so $W=10$ in ordinary cochains. The differential is
$$
 dX=-[X,X]/2,\qquad dY=-[X,Y].
$$
The [five-translation comparison](../../../../wall/branch.md#translation-comparison-at-fixed-count) at $W=10$ identifies the integrated test at eight vectors with $p=13,m=1$, relative to $\mathfrak{sl}_5$ for strict vectors and absolute for positive vectors. Indeed at $5-j$ translations there are $h+j$ other odd vector slots. Including the Koszul degree $j$ gives weight $15+5(h+j+m)>5+5(h+j)$ for the truncated-slot test. The comparison also applies at $m=0,2$.

Let $E$ multiply each order-$j$ slot by $j-1$. Define odd derivations
$$
 DX=Y,\quad DY=0,\qquad IX=0,\quad IY=EX .
$$
They preserve relative cochains since the linear component of $EX$ vanishes. On generators,
$$
 dD+Dd=dI+Id=0,\qquad D^2=0,\qquad DI+ID=E.
$$
For example $I(dY)=[X,EX]$ cancels $d(EX)$. The top translation projection commutes with $D$ up to the fixed orientation sign. A term replacing a translation would need six translations before projection.

Write $K$ for the ordinary closed cochain corresponding to the quadratic coefficient. Modulo $d$-boundaries in this subcomplex and changes $DZ$ with $Z$ a closed pure-vector generator, the class of $K$ injects by $D$ into
$$
                H^{12}(\mathfrak s;\operatorname{Sym}^2\mathfrak s^\vee)_{W=10}
$$
or the corresponding relative group, using finite Taylor cochains. In fact
$$
 DK=dR\quad\Longrightarrow\quad
 K=\tfrac1{10}D(IK)-\tfrac1{10}d(IR),\qquad d(IK)=0 .
$$
Under the indicated substitution $D$ is the quadratic vector replacement $d_2$. This implements the [simultaneous generator change](../../../retained.md) while preserving the zero pure-vector coefficient. Higher relative-degree primitives could give further identifications. For an extendible coefficient the next equation $d_0 A_4=-d_2 A_2$ forces the image of $[DK]$ after the substitution into four forms to vanish. Injectivity of this particular substitution on cohomology is not assumed.

The [two-term translation lift](connecting.md) splits off the scalar classes detected by integration. The [joint calculation](bracket/) gives
$$
             465380=54158+411220+2,\qquad
             662943=101877+561066 .
$$
The first equality removes the four-index class at eight slots. The second removes the simultaneous kernel of integration and the total gradient on the five-index strict group at nine slots. The gain of two from the first equality is omitted from the second calculation. The induced [change at fourteen](connecting.md#return-to-the-physical-coefficient) includes the term at a single field strength.

## Support of the marked-vector test

Write $Y_0$ for the constant vector and $B$ for the matrix of its first Taylor derivative, with trace zero. For $W=10$ and $m=1,2$ the absolute and relative cohomologies are supported at $Y_0=0$. The locus there with $\operatorname{rank} B\le3$ contributes no support below degree fourteen, counting all support shifts in $p$. Thus restricting the supported calculation to $\operatorname{rank} B\ge4$ gives an isomorphism in degree twelve and an injection in degree thirteen.

First work absolutely where $Y_0\ne0$. Adapt the [moving frame](../../../../../curvature-coupling/fourth-order/affine/RANK4.md) to a vector. On a chart where a component $\lambda$ is invertible choose a volume-one matrix $G_0$ with last column $Y_0/\lambda$ and four fixed complementary columns. Over the finite étale fourth-root extension use
$$
 G=G_0\operatorname{diag}(\lambda^{-1/4}I_4,\lambda),\qquad G\partial_z=Y_0.
$$
In coordinates $(y,z)$ the stabilizer of $\partial_z$ consists of $H(y)+\psi(y)\partial_z$, with $H$ divergence-free on the four-plane. Substitute $Y=Y_0$ and $X(u)=(dG)G^{-1}u+Gx(G^{-1}u)$, where $x$ ranges over this stabilizer and $dG$ uses the base de Rham differential. The chain identity follows by differentiating $G\partial_z=Y_0$. Filter by the count of letters other than $Y_0$, counting base differentials on the target. The order-$(j+1)$ divergence-free fields map onto order-$j$ ones by $\partial_z$ for $j\ge1$. Integrate the given field in $z$, then cancel the remaining $z$-independent divergence by a horizontal antiderivative. Thus the complementary pairs contract and the linear slot splits into the stabilizer and five base differentials. This proves the comparison as in the cited frame calculation. The fixed cost $W+m$ bounds positive jet orders, since only the five odd translations have negative cost.

For the scaling of weight $W+5m$, one has $G(s^4Y_0)=G(Y_0)\operatorname{diag}(s^{-1}I_4,s^4)$. Horizontal ghosts then have weight zero and vertical ghosts weight $-5$. At vertical count $k$ the base de Rham weight $W+5m+5k$ is positive. Euler contraction kills each summand. The two gradings commute with this contraction, and averaging and Čech descent give the absolute assertion.

For passage to relative supports use the [invariant Cartan comparison](../../../support.md#the-relative-puncture). In particular one can resolve the nonzero-vector open by an auxiliary covector $\xi$ with $\xi(Y_0)=1$ and its differential. For an open given by nonvanishing of a list of minors use a dual variable pairing with that list to one. These affine-fibre resolutions compute the open complexes by de Rham contraction on principal charts and intersections. Products of opens use both resolutions. The invariant Cartan filtration by polynomial degree has the underlying absolute cohomology tensored with Cartan variables on its first page, followed by invariants, exact on these rational modules. The linear vector slot is a connection, so basic cochains give the same relative model. Ghost, auxiliary de Rham and support degrees are bounded below and the Cartan variables have degree two. This applies to the cones of restriction as well. Thus absolute vanishing below a given degree implies the same relative vanishing.

Use the [support shift and incidence bound](../../../../../curvature-coupling/fourth-order/affine/GLOBAL.md#support-shift). At rank $r>0$ the rank conditions in traceless matrices have codimension $(5-r)^2$ by trace transversality. Rank zero has codimension 24. The five equations $Y_0=0$ have spatial rank $r$. Hence ranks at most two already have shift at least fourteen. At rank three the codimension is nine. Restrict the spatial derivatives of the four independent matrix equations to the two-dimensional kernel of $B$. At rank two of this derivative matrix the shift is $9+3+2=14$. At rank $k<2$ the extra codimension is at least $4-k$ by the incidence bound, since differentiating the next divergence-free jet in any fixed nonzero direction is onto by the same antiderivative argument. This proves the support claim.

The [Laurent calculation](top.md) removes all additional pole degrees above five and the shortest length at degree five, after the allowed pure-vector change. It includes the four-translation contribution to the insertion and a derivative at a repeated eigenvalue. This argument does not require an invertible matrix.

## The regular invertible chart

For the relative group of $K$ at degree thirteen, assume $B$ invertible with five distinct eigenvalues $\lambda_i$ and no opposite pair. On the ordered spectrum the cohomology module is zero locally away from the following finite union, up to permutations and common rescaling.

* Thirteen planes in the trace-zero spectrum.
* A further 104 lines through the origin.

The planes and lines are listed in the [rank transcript](verify.log). In particular if $\lambda_i\ne\lambda_j+\lambda_k$ (allowing $j=k$) and $\lambda_i\ne-2\lambda_j$ for distinct indicated indices, only the following two projective spectra remain in this test:
$$
                   (13,5,4,-6,-16),\qquad(13,6,4,1,-24).
$$
This also gives vanishing on every homogeneous invariant principal open avoiding the excluded sets. No global Čech vanishing on a nonaffine union or nonzero class on any excluded locus follows from this test.

Indeed the five Laurent normals $Y_0$ and the five independent translation ghosts $dY_0$ consume degree ten. The [simple-pole comparison](../../../../../curvature-coupling/fourth-order/affine/GLOBAL.md#support-shift) sets $Y_0=X_0=0$. Its multiplier is invariant and horizontal on the Laurent row, as insertion in $dY_0$ gives a multiple of $Y_0$ annihilating the simple poles. It also intertwines $D$, which kills both factors. The quotient retains the linear connection, so the comparison descends to relative cochains. After omitting $X_1$ and taking invariants, $B$ is inert. The remaining letters are positive-weight $X_j,Y_j$ for $j\ge2$ with
$$
 dX=-[X,X]/2,\qquad dY=[Bx,X]-[X,Y]
$$
where $Y$ in this display denotes only the higher terms. The residual ghost degree is three and $W=10$. In a diagonal frame take the diagonal torus invariants. This is the usual description on the ordered simple spectrum since diagonalizing frames differ by this torus. Permutations give descent. At fixed $W$ the resulting complex is finite free on the ordered eigenvalue base before taking the homogeneous $m$-piece, since $B$ has weight zero and every remaining letter has positive weight. Exactness at a fibre in ghost degree three implies exactness in a neighbourhood by the unit minors of the two adjacent maps. The differential is linear over this base. Homogeneous pieces on invariant principal opens are direct summands under scaling.

At each fibre restriction to modes commuting with $Bx$ is a quasi-isomorphism. Filter by count of the positive-weight letters. The linear term pairs every nonresonant $X,Y$ and the resonant subspace is a Lie subalgebra. In coordinates write the modes as
$$
 x^\mu\sum_{i\in\text{coordinate directions}} c_i x_i\partial_i,
 \qquad \mu\cdot\lambda=0,\qquad 1\le |\mu|=\sum_{i\in\text{coordinate directions}}\mu_i\le10 .
$$
For nonnegative $\mu$ the condition $(\mu+\mathbf1)\cdot c=0$ gives four dimensions. The only other case has one entry $-1$, all others nonnegative, with $c$ supported on the negative entry. For labels $\mu,\nu$ and coefficients $c,e$ the bracket has label $\mu+\nu$ and coefficient $(\nu\cdot c)e-(\mu\cdot e)c$. The torus and weight force the sum of labels in each word to be $2\mathbf1$.

Project each label to $(\mu_i-\mu_5)_{i=1}^4$ using the trace relation. In a word of length at least three at least one cost $|\mu|$ is at most three and all but at most one are at most four. The last projected label is fixed by the others. Hence every relevant word lies in the span of the resonant projected labels of cost at most four. That span has dimension at most three. If the middle space is nonzero its basis may start with a label of cost at most three. Any incoming word omitted by this restriction has zero image since splitting a mode conserves the projected label. The restriction includes every outgoing word.

The [enumeration](resonance.py) takes the first sorted label through cost three and adds arbitrary independent labels through cost four. It removes spectra forced to have zero, repeated or opposite eigenvalues. For dimension two the transcript stores the primitive exterior product of the two projected labels in coordinate-pair order $12,13,14,23,24,34$. Its skew matrix annihilates $(\lambda_1,\ldots,\lambda_4)$. For dimension three it stores the primitive spectrum itself. The ten initial candidates, 600 planes and 22,915 lines cover all cases. Lines in the thirteen excluded planes are already accounted for.

At length $l$ and ghost count three, form the incoming and outgoing matrices from length $l-1$ with two ghosts and to length $l+1$ with four ghosts. The remaining letters are commuting. Use the bracket above for $dX,dY$, with exterior sorting and ordinary Leibniz multiplicities. For nonnegative labels solve for the first component of $c$. All denominators are units modulo $1009$. The rank sums over that field lower-bound the characteristic-zero rank sums, and the consecutive products vanish. Each unresolved entry prints the deficiency followed by tuples of length, dimension, incoming and outgoing ranks. A positive deficiency here is only an upper bound.

## Replay

Run from this directory with NumPy and python-flint.

```sh
(python3 -IB dimensions.py && python3 -IB resonance.py) | cmp - verify.log
```
