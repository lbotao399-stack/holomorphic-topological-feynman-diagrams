# Zero relative momentum on the six-spinor three-space

Use the [open gauge calculation](six-global.md), with $N$ open
letters and no remaining spinor momentum. Let $\mathcal M$ be
this open cohomology sheaf with the canonical twist. Take the
physical sign. We give bounds on $H^c(\mathcal M)$ for
$0\le c\le2$ at $7\le N\le11$. The old currents stay separate.

## Generic sections

Delete the [split lines](six-fresh.md#the-local-equations) from
$\mathbb P^3$. On the complement the singleton creation has
constant rank five. Filter by path count plus spinor momentum
order. The first cohomology calculation there is the regular
Koszul contraction, so only zero momentum survives. The quotient
of the singleton species is a line. Write $W$ for the relative
axes and $Z$ for the three creation directions. The exact
sequence on this open set gives
$$
 0\longrightarrow W\longrightarrow\operatorname{Sym}^2 Z
        \longrightarrow\mathcal L\longrightarrow0,\qquad
 \mathcal L=\mathcal O(8)\otimes\operatorname{sgn}.
$$
Indeed $\det(\operatorname{Sym}^2 Z)=(\det Z)^4$, and
$\det W$ is the underlying permutation sign. Consequently
with $b$ singletons and the remaining word lengths $m_i\ge2$,
$$
       0\le b\le5,\qquad b+\sum_{\mathrm{longer\ words}\ i}m_i=N .
$$
The spatial factors are one column of size $b$ and one column
of each size $m_i$. Every spatial type of $\mathcal M$ modulo
torsion, in **any** sheaf degree, must occur on this list.
Indeed an absent isotypic sheaf vanishes on the dense open
set and hence in the torsion-free quotient.

For $c=0$ take the leading path symbol there. A section in
the torsion-free quotient is detected on the complement of
the lines. For a Schur type $\lambda=(i,j,k)$ of the longer
word species its leading section belongs to
$$
 H^0\big(\mathbb P^3,\mathcal O(8b-20)\otimes S_\lambda Z\big)
              \otimes\operatorname{sgn}^{\,b}.
$$
The extension across codimension two uses the locally free
homogeneous bundle in this display. It imposes no prescribed
vanishing order along a line. This avoids assuming that
elimination of the other singletons is regular on that line.

In the [four-dimensional realization](six-global.md#characters)
$Z=R^*(1)$ and $\det R=\mathcal O(1)$. The bundle before the
sign is
$$
             S_{(i-k,i-j,0)}R(d),\qquad d=8b-20+j+k .
$$
There are no sections for $d<0$. For $d\ge0$ the space is
$S_{(d+i-k,i-k,j-k,0)}U^*$ by Borel-Weil. To bound the
longer species, append a horizontal two-strip for each odd
word, a vertical two-strip for each even word. This permits
ordered words throughout. The [signed character](six-zero.py)
averages over the same rotations as the six-spinor section
test. The two modular evaluations determine the character
multiplicities since the dimension of each tested Schur
representation is below the product of their primes.

The [record](six-zero.log) gives the following restrictions
on the spatial first row.
$$
\begin{array}{c|c|l}
 N&\text{maximum width allowed}&
          (b;\ \text{longer lengths};\ \lambda)
          \text{ when indicated}\\ \hline
 7&\text{absent}&\\
 8&3&(4;2,2;220),\ (4;4;110),\ (5;3;200)\\
 9&4&(3;2,2,2;222)\quad\text{at width four}\\
 10,11&4&
\end{array}
$$
At nine, $\det^2 Z$ in $(\Lambda^2 Z)^{\otimes3}$ is
alternating on the three factors, by the duality of
$\Lambda^2 Z$ with $Z$ up to determinant. The spatial
three-doubleton factor therefore belongs to
$\Lambda^3(\Lambda^2 E)$, with shapes $(3,1,1,1)$ and
$(2,2,2)$. Adding the singleton column of size three
excludes $(4,3,1,1)$, $(4,3,2)$ and $(4,4,1)$.

## Local torsion

Use the [three mixed edges](six-fresh.md#the-local-equations)
after contracting the three transverse momentum directions.
In a graph chart keep mixed words of all lengths and only
lengths three and five on each pure pair. The inclusion with
the two pair-sum momenta is a comparison by the path-count
filtration. The three deleted first-jet columns project
invertibly to the square monomials, so the transverse Koszul
contraction proves this directly. The action summed within
one pair has no double contraction, since its two annihilation
squares cancel. Its substitution on an old end extends an
incident word. On a word with both ends on that pair the
two substitutions give the commutator, zero in the exterior
projection. On the mixed edges the two endpoint actions
are opposite. Thus on each edge, up to orientation and a
nonzero rescaling of its coordinate, the exterior action is
$$
                        H+tX .
$$
Here $H$ wedges a new letter on each existing word and $X$
creates a singleton. The momenta differentiate in the
three cyclic differences of the pair sums. The pure words
are passive.

Let $A=\Lambda^\bullet E$ and $I=\Lambda^+E$. We record
the module splitting needed at zero momentum. At $t=1$
use the submodules of path count $p\ge w$. The quotient
$p<w$ for $w\ge2$ is
$\operatorname{Sym}^{w-1}_{\mathrm{gr}} A$ by
[filling the empty factors](root-torsion.md#filling-the-empty-factors).
This is free over $A$. On ordered factors wedge by the
diagonal copy of $E$ is free, and permutation averaging
takes an $A$-linear direct summand. Graded projectives are
free over the exterior algebra by lifting a homogeneous
basis modulo $I$. The successive kernels between these
free quotients are therefore free. Split successively at
each path count $p\ge2$, keeping the bottom quotient with
$p=0,1$ together. All choices can be made in homogeneous
spatial degree and linear-equivariantly.

Restore $t$ by multiplying every higher path correction
from $p$ to $p'$ by $t^{p'-p}$. The triangular changes and
their inverses are finite in each weight. Equivalently,
at fixed $p$ minus the parameter exponent one has exactly
the preceding truncations. Thus each edge splits over its
parameter into free $A$-summands and one block
$$
        \mathbb C[t]\cdot1\oplus I[t],\qquad
        v\cdot1=tv,\qquad v\cdot u=v\wedge u\quad(u\in I)
$$
for $v\in E$. The constant generator is even. Only the
displayed block can require an augmentation ideal.

At zero momentum take coinvariants of the two differences.
After suppressing the passive free generators, this is the
graded tensor product over $A$ of the three factors. At
a fixed parameter grade each displayed block gives $A$ or
$I$, according as its cutoff is nonpositive or one. For
$r$ factors $I$ the multiplication map to $A$ is injective
in exterior degree $n>r$. Indeed a spare letter allows
any selected two letters to be placed on one factor and
alternated. Moving a letter between factors uses precisely
the balancing relation. All distributions with positive
degrees in the $r$ places are connected by these moves,
so the exterior product gives the inverse identification.
At $n=r$ the kernel for $r\ge2$ is
$$
                  E^{\otimes r}/\Lambda^r E
$$
using the alternating summand. Multiplication by the matching
parameter lowers a positive cutoff to zero and kills this
kernel. After inverting the parameters all multiplication
maps are isomorphisms onto their images. These kernels
therefore give exactly the torsion.

With three active cutoffs, the three mixed singletons put two
ends on each pair. On a quarter turn of any one pair the
twist $(\det Z)^{-10}$ contributes $-1$ and the two ends
also contribute $-1$. A transposition requires $-1$ in all.
Hence each pair needs an odd number of pure triples or
quintuples. This costs at least $3+3\cdot3=12$ letters.
There is no point submodule in the stated range.

### The split lines

With two active cutoffs, take the isolated pair to be the
first one. The two mixed singleton columns are $12,13$.
Their kernel is $\operatorname{Sym}^2 E$. The same quarter
turn on pair one requires an odd number of pure triples or
quintuples there. There are at least five letters in total.
The remaining words on the other four axes have their
binary zero-order quotient. At a general point of the line
its spatial types use columns of lengths two through five,
since the remaining binary singleton contracts there.
These give the spatial bound also on $H^1$ of the torsion,
because an isotypic part absent generically on every line
would be supported at points. Its $H^2$ is zero.

For sections we need regularity at the intersections.
Restrict to this line and take the two mixed singletons,
symmetric in the spatial directions. This coefficient maps
to the binary lattice modulo its point torsion. In the
local splitting the two active cutoffs give precisely one
singleton on each incident edge modulo the two transverse
parameters. All higher-path corrections there vanish on
the line. The third edge has the ordinary binary quotient
by its one active direction. If its cutoff is also one,
the only further kernel is the three-cutoff term already
excluded. Thus the map is regular to the binary quotient
at the triple points and detects the torsion generically.

For the frame comparison, first omit only the transverse
momentum of pair one and its pure singleton on the split
line. Contracting the two other transverse directions can
still be done on each upper bound on the mixed path count.
The preserving creation test uses only binary square
monomials. In the reduced graph chart the differential on
the line preserves the mixed path count, since the two
incident parameters are zero. At mixed count two project
to length one on each mixed path. A one-end join there
would increase a length. In a change of binary frame a
contraction involving a mixed end either increases such
a length or reduces the mixed count. These operations
give zero on the projection. The remaining change is
exactly the binary frame change on the other words. This
also proves independence of the chosen transverse
contractions on overlaps.

Since the two singletons are odd, their symmetric spatial
part uses the exterior square of the binary species.
This is $\det Z_{\mathrm{bin}}=\mathcal O(2)$.
The isolated species is constant. The original twist
$\mathcal O(-20)$ thus gives precisely the binary twist
$\mathcal O(-18)$. The binary open degree is at most
$11-5=6$. The [free binary calculation](free-sections.md#global-rank-calculation)
has zero sections throughout that range, before imposing
any further signs. The torsion section vanishes on every
open line and hence everywhere. In particular the generic
section bounds above also hold for the whole sheaf.

## Low transport degrees

The [current calculation](six-low.md#zero-remaining-momentum)
removes all the positions through two nonlinear vector fields,
including the smaller weights of the global gauge calculation.

~~~sh
python3 -IB six-zero.py | cmp - six-zero.log
~~~
