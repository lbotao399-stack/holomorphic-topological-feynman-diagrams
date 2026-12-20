# Flavour insertions with a common root in rank-one ABJM

In the relative zero-flux sector the binary product is
[ordinary multiplication](README.md). Higher contacts are
detectable even after quotienting by this multiplication.
For every $m\ge1$ there is a nonzero differential in degree
$2m+1$ of the **auxiliary parameter filtration**, supplied by
one $2m$-loop fan per ordering. Its image gives torsion of
exact order $\hbar^{2m}$ in the marked complex. These are
properties of the specified module of insertions. The
unextended $\mathbf Q$-cohomology is free over the formal
series ring.

Use $U(1)_k\times U(1)_{-k}$, $k\ne0$, with the four scalar
letters $\phi^i=A_1,A_2,B_1,B_2$ in that order. Their charges
are $1,1,-1,-1$. The odd partners $\psi_i$ have the opposite
charges. Use $\partial=\partial_z$. The matrix $M$ acts
separately on the two charge subspaces. The odd insertion
$$
 X=\psi_i M^i{}_j\phi^j
$$
is closed. At tree level this is charge cancellation, and a
positive even loop would require at least two dual letters.
Odd loops vanish. Use separate [auxiliary pairs](../../foundations/bv/marked/common.md)
for repeated insertions of $X$. The parameters $s_i$ and the
root letters $b_{{\rm aux},i}$ are both odd and anticommute.
Only their labels in this calculation enumerate marks.
All parameters are on the left in increasing label order.

## Exact fan contribution

Project to the gauge-invariant matter jet model, as justified
below. For any matter root $B$ the coefficient of $s_1\cdots s_r$
in $\mathbf Q_s(b_{{\rm aux},1}\cdots b_{{\rm aux},r} B)$ is zero
for even $r>0$. For $r=2m+1$ it is exactly
$$
 \boxed{\displaystyle
 \frac{1}{(2m)!}\left(\frac{\hbar}{2\pi}\right)^{2m}
 (\partial^m\psi_i)(M^{2m+1})^i{}_j(\partial^m\phi^j)B .}
 \tag{1}
$$
The case $m=0$ is $XB$. The power of $M$ is an ordered matrix
product. For different matrices replace it by the average over
all permutations of the $r$ matrices. Exchanging two labels
changes sign on the parameters and on the auxiliary root
letters, so their contributions **add**.

In the matter model there are no interaction vertices other
than the $r$ varied entries. The loop number is $n=r-1$,
and the $n+1$ marks saturate the [root bound](../../foundations/bv/marked/common.md#the-auxiliary-module).
Deleting the root leaves a tree. Each insertion has only two
matter slots. Hence the tree is a path, with one free $\psi$
at the start and one free $\phi$ at the end when oriented by
the contraction $\phi\to\psi$. Every directed ordering occurs
once. The factorial of the integrated entries has already
cancelled against the assignments of the distinct parameters.
In particular a reversed path is included with the reversed
matrix order. There is no additional reflection divisor.

Take $n=2m$. For the chosen orientation put the path vertices
in order $0,\ldots,n$. The [edge order](../../../code/htk/graph.py)
alternates a path edge and its starting spoke, followed by the
last spoke. Use the [fan dividers](../../../papers/unified/sections/a13_three.tex)
and the [three-dimensional heat factor](../../../explore/physics/3d-induced-level/fan_sign.md).
With $\lambda_0,\lambda_n$ the two surviving momenta, the
result per directed path before its ordered Wick sign is
$$
 \left(\frac{\hbar^2}{16\pi^2}\right)^m
 \frac{\mathcal K_{\mathrm{Fan}_n}}{\pi^m}
 =
 \left(\frac{\hbar^2}{16\pi^2}\right)^m
 \frac{2^n(\lambda_0\lambda_n)^m}{(n+1)(n!)^2}.
$$
For $n>0$, the scalar coefficient of the kernel follows by
integrating the Pfaffian density. With $\mathrm B$ the Euler
beta integral it is
$$
 \frac{(n-1)!!}{2^m}
 \frac{\mathrm B(1/2,m+1)}{m}
 \prod_{i=1}^{n-1}\frac{2\,\mathrm B(3/2,i/2)}{n+1-i}
 =\pi^m\,\frac{2^n}{(n+1)(n!)^2}.
$$
Moving the $r$ parameters left gives $\binom r2$ crossings
with odd matter letters and $r(2n+1)$ with the Wick derivatives.
Write $b_i$ for the auxiliary letter of vertex $i$ and now
label the odd matter copies by their path positions.
The order of the removed odd letters followed by the survivor is
$$
 \psi_1,b_0,\psi_2,b_1,\ldots,\psi_n,b_{n-1},b_n,\psi_0 .
$$
Relative to all $\psi$'s first this gives
$\binom n2+2n+1$ inversions. The total is even. Multiplying by
$(n+1)!$ orders and applying the source derivatives gives (1).

## First nonzero higher contact

Take three independent insertions. For each charge doublet use
$E_{ij}$ for matrix units within that block. On the ordered
matrices $E_{11},E_{12},E_{22}$ only the path $123$ survives.
The root $B=\psi_1\psi_2\psi_3\psi_4$ has charge zero and
$X_iB=0$ for **every** neutral bilinear. The coefficient is
$$
 \frac{\hbar^2}{48\pi^2}
 (\partial\psi_1)(\partial\phi^2)\psi_1\psi_2\psi_3\psi_4 .
$$
Any boundary from an ordinary multiplication by one of the
bilinears contains an undifferentiated scalar. This coefficient
contains none. The full covariant target uses $\nabla$ on
the two differentiated letters. It is a cocycle. Setting
the connection to zero gives the displayed term.

The map with this root, from the symmetric cube of the eight
neutral matrices to the quotient by all eight ordinary
multiplications, has dimension of source $\binom{10}3=120$
and rank eight. Indeed the output always pairs one first
derivative in each of the two slots in the same charge block.
In the order $E_{11},E_{12},E_{21},E_{22}$ the four triples
$$
 (E_{11},E_{11},E_{11}),\quad
 (E_{11},E_{11},E_{12}),\quad
 (E_{22},E_{22},E_{21}),\quad
 (E_{22},E_{22},E_{22})
$$
give the diagonal matrix $\operatorname{diag}(6,2,2,6)/3$
after removing $\hbar^2/(16\pi^2)$. This works in each block.
For the three traceless inputs $E_{12},E_{21},E_{11}-E_{22}$
the hatted answer is $(E_{11}-E_{22})/3$ in the two derivative
slots.

## Detection at every even loop order

Use $M=E_{11}$ repeatedly. Filter the auxiliary complex by the
number of parameters $s_i$. The matter model has zero
differential at parameter degree zero. For $r=2m+1$ use
$$
 B=\prod_{j=0}^{m-1}
       (\partial^j\psi_1)(\partial^j\psi_3)
$$
in the given order. Every term below degree $r$ kills
$b_{{\rm aux},1}\cdots b_{{\rm aux},r}B$ by repetition of an odd
jet. The degree-$r$ term in (1) is nonzero. No incoming
differential can remove the source, which has parameter
degree zero. Every lower image in the target lies in the
ideal of the ambient jet algebra generated by
$\phi^1,\partial\phi^1,\ldots,\partial^{m-1}\phi^1$. The displayed
target contains none of these factors. This argument includes
changes of representative at intermediate steps because it
holds term by term for **all** inputs to every lower operation.

Consequently the degree-$r$ differential is nonzero. With
exactly $r$ pairs, the top state
$$
 s_1\cdots s_r(\partial^m\psi_1)(\partial^m\phi^1)B
$$
is closed. Its multiple by $\hbar^{2m}$ is exact, and no
smaller power is exact. To see the latter, set the lower scalar
jets to zero in the target. Only order $2m$ in (1) can produce
its monomial, and the coefficient ring contains no inverse
powers of $\hbar$. In particular replacing the marked action by
ordinary multiplications alone loses a differential at
arbitrarily high filtration degree.

## Why the gauge fields can be eliminated

Use the subcomplex of [isotropic reduction](isotropic.md) with
the matter jets, the connection combination $\beta$ and the
positive ghost jets of $\alpha$. It is stable under the full
projected action $\mathbf Q_s$. For positive loop number all
vertices have degree at least two. A Chern–Simons vertex must
contract both ghost legs and gives the zero inverse pairing of
the charges. A matter coupling cannot contract its ghost
against any retained connection. Its two matter legs therefore
contract and its ghost receives a derivative by the bivalent
vertex argument. Such a term maps to zero in the matter
projection. A retained connection or positive ghost jet at
the root cannot disappear in a surviving term. At zero
loops the original differential is the one in the isotropic
calculation, and a single mark multiplies by its $X$.
The rank-one ABJM superpotential vanishes.

Thus both inclusion of the subcomplex and projection to matter
commute with the marked differential. In the filtration by
parameter degree their degree-zero maps are cohomology
isomorphisms by the original reduction, tensored with the
auxiliary variables. The finite filtration then gives
isomorphisms on all later pages and on the full cohomology.
This comparison uses **undifferentiated** auxiliary root letters.
Allowing all jets of the auxiliary letters would introduce
other possible incoming operations.

## Checks

[Block ranks and torsion](blocks.md) give the full repeated-input
calculation. [Wick replay](triple.py) rebuilds the six labelled
kernels and tests 512 ordered triples on two roots. It also
checks the covariant target at opposite unit levels.
[Higher replay](contacts.py) tests the oriented Pfaffian form
directly through six loops, the Euler integrals and 5,439 signs
through 40 loops, and 102 exact ranks before changing basis.
See the [three-mark log](triple.log) and [higher log](contacts.log).

~~~sh
python3 -B triple.py | cmp - triple.log
python3 -B contacts.py | cmp - contacts.log
~~~
