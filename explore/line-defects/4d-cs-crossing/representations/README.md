# Which irreducible Wilson lines survive the ordered contacts?

Use the [straight-line gauge, trace form and orientation](../README.md) on $\mathbb R^2\times\mathbb C$. Let $U$ be a finite-dimensional irreducible $\mathfrak{sl}_N$ module with action $\rho$, $N\ge2$. As in the [jet recursion](../fourth/variation/higher.md), take a homogeneous linear connection on holomorphic tests $X$ at the line,
$$
 E(X)=\sum_{\substack{j\ge0\\\text{Taylor orders}}}\hbar^j E_j(X^{(j)}(0)),\qquad E_0=\rho .
$$
Each $E_j$ intertwines the constant algebra. No change of line space is allowed. A constant spectral translation adds a multiple of $\rho$ to $E_1$.

* A nonempty rectangular highest-weight diagram after removing determinant columns has one solution modulo translation. The trivial line has zero coupling.
* Every other diagram has **two**, both requiring a first derivative beyond translation. Both extend to every order. The [crossing with the defining line](crossing.md) distinguishes them without comparing gauges.

These are statements about the given ordered integrals. The Yangian obstruction and its relation to quantizing a line are discussed in [CWY I, §8 and Appendix C](https://arxiv.org/abs/1709.09993). Here we retain the finite part of each two-loop contact and determine the return scalar from the two bends.

## The two-loop test

Extend $\rho$ to all matrices by zero on the identity. For the trace coordinate $X$ on the dual matrix algebra, let $\sigma$ denote Poincaré–Birkhoff–Witt symmetrization followed by the action on $U$. Thus each linear factor $\operatorname{Tr}(A X)$ becomes $\rho(A)$ and all word orders have equal weight. On traceless matrices $A,B$ use
$$
 F(A)=\sigma\operatorname{Tr}(A X^2),\quad
 G(A)=\sigma\operatorname{Tr}(A X^3),\quad
 Q(A,B)=\sigma\operatorname{Tr}([[A,X],X][B,X]).
$$
Write $B_h$ for the two-input Ward contact at order $\hbar^h$. For the local spectral coordinate $z$, the [six ordered integrals](../quantum-line/README.md) and [principal tree faces](../fourth/variation/signs.md) give
$$
 B_2(zA,zB)=\frac{Q(A,B)}{12}
 +\frac{N^2}{24\pi^2}\rho([A,B])
 +[E_1(A),E_1(B)]-2E_2([A,B]).
$$
Reflection in the horizontal line normal kills odd **undecorated** orders even with derivatives on the kernels. This excludes a one-loop integral decorated by $E_1$. At order one the tree terms cancel by equivariance. At order two a constant test gives zero by the three-input identity below.

The identity needed to solve the contact in every representation is
$$
 \frac{Q(A,B)}{12}+\frac{[F(A),F(B)]}{4}
 =\frac{G([A,B])}{3}+\frac{N^2-4}{48}\rho([A,B]).
$$
Work first in the enveloping algebra of all matrices. The cubic symbol of $Q$ is
$$
 3\operatorname{Tr}(A X^2 B X-A X B X^2)+\operatorname{Tr}([A,B]X^3).
$$
That of the commutator is the trace of $X[AX+XA,BX+XB]$, equal to
$$
 -\operatorname{Tr}(A X^2 B X-A X B X^2)+\operatorname{Tr}([A,B]X^3).
$$
The cubics therefore agree. The anti-involution negating generators acts by minus on both sides, leaving only degree one to check in the symmetrized basis. An equivariant alternating matrix-valued expression in two traceless matrices is a multiple of $[A,B]$ by the invariant contractions of two matrix inputs and one output. Indeed a closed trace with one input vanishes, one with both is symmetric, and the only open orders are $AB,BA$.

To read the multiple, use the defining action of **all** matrices before setting the center to zero. On traceless arguments $F$ gives $N/2$ times the argument and $G$ gives $(N^2+3)/6$ times it. For an off-diagonal matrix unit $E_{ij}$ multiply $E_{ik},E_{kl},E_{lj}$ in all six orders and contract the two internal labels. The coefficients are $N^2,1,1,0,0,1$. The [one-slot Ward contraction](../powers/README.md#2-explicit-second-derivative-connection) gives $Q=(1+N^2/6)[A,B]$. The remaining coefficient is
$$
 \frac{1+N^2/6}{12}+\frac{N^2}{16}-\frac{N^2+3}{18}
 =\frac{N^2-4}{48}.
$$
This proves the identity before taking any quotient by the center. Return to the center-zero action. Both choices
$$
 \boxed{E_1=\pm F/2,\qquad
 E_2=\frac{G}{6}+\left(\frac{N^2-4}{96}
                           +\frac{N^2}{48\pi^2}\right)\rho}
$$
kill $B_2$. A translation by $\ell\hbar$ sends these to $E_1+\ell\rho$ and $E_2+\ell E_1+\ell^2\rho/2$.

### Adjoint line

For a traceless input state $D$, with $\rho(A)D=[A,D]$, the products give
$$
 F(A)D=\frac N2(AD+DA)-\operatorname{Tr}(AD)I,\qquad
 G(A)D=\frac{N^2+6}{6}[A,D].
$$
Indeed in the quadratic the two mixed products give $-\operatorname{Tr}(AD)I$ after using $\operatorname{Tr}D=0$. In the cubic take $A=E_{ij}$ off diagonal. The all-left and all-right terms together give $(N^2+3)[A,D]/6$. Taking two left multiplications and one right in the six orders above contributes
$$
 -DA-\frac12 AD-\frac N2\operatorname{Tr}(AD)I,
$$
and one left and two right gives $AD+DA/2+N\operatorname{Tr}(AD)I/2$. Equivariance extends the result to traceless $A$. Thus
$$
 E_2=\left(\frac{11N^2+36}{288}+\frac{N^2}{48\pi^2}\right)\rho .
$$
For commuting $A,B$ the undecorated integral acts by
$$
 \frac{Q(A,B)D}{12}
 =-\frac14[F(A),F(B)]D
 =\frac N4\big(\operatorname{Tr}(BD)A-\operatorname{Tr}(AD)B\big).
$$
At $N\ge3$ take $A=\operatorname{diag}(1,-1,0,\ldots)$ and $B=D=\operatorname{diag}(1,1,-2,0,\ldots)$. The answer is $3NA/2$, invisible to any second derivative or pure translation. Either first derivative above cancels it. At $N=2$ the symmetric traceless product vanishes and the second derivative agrees with the [symmetric square](../powers/README.md).

## Necessity from two added boxes

Let $V=\mathbb C^N$ be the defining module, and take row lengths $\lambda_1\ge\cdots\ge\lambda_N=0$ for $U$, with $|\lambda|$ boxes. Use the trace tensor on $U\otimes V$,
$$
 T=\sum_{\substack{1\le i,j\le N\\\text{trace-dual units}}}
       \rho(E_{ij})\otimes E_{ji}.
$$
The Pieri decomposition is multiplicity free, one summand for each addable row $i\le N$. On it $T$ has eigenvalue
$$
 x_i=\lambda_i+1-i-|\lambda|/N .
$$
Indeed twice the all-matrix tensor is the difference of quadratic Casimirs on the output and inputs. The defining Casimir is $N$, and the Casimir on $\lambda$ is the sum over rows of $\lambda_j(\lambda_j+N+1-2j)$, obtained by putting raising operators on the right. Adding in row $i$ changes this by $N+2(\lambda_i+1-i)$. The center subtraction on the tensor is $|\lambda|/N$.

Pairing an equivariant jet $J$ extended by $J(I)=0$ against the same matrix units gives an invariant operator, hence a polynomial $f(T)$ by interpolation at these distinct eigenvalues. Conversely take the traceless part on $V$ to recover a jet. One can therefore work modulo scalar operators. In this correspondence
$$
 \rho\longleftrightarrow T,\qquad
 F\longleftrightarrow T^2+\frac N2T \pmod{\mathbb C I}.
$$
In the $jk$ matrix entry of $T^2$ the product is $\rho(E_{ij})\rho(E_{ki})$ contracted over the internal label. Its difference from the symmetric order is $-N\rho(E_{kj})/2$ by the commutator and the zero center.

Put $J=E_1$. The two-loop condition requires
$$
 [J(A),J(B)]-\tfrac14[F(A),F(B)]=K([A,B])
$$
for an equivariant $K$. Denote its polynomial by $k$. On $U\otimes V\otimes V$ let $T_1,T_2$ act with the first and second copies of $V$, respectively, and let $P$ exchange them. Pairing both tests against matrix units replaces the right-hand side by $[P,k(T_1)]$, since $[T_1,T_2]=[P,T_1]$ by multiplication of units. This last rule extends to $K$ by applying $K$ to the bracket in the first tensor slot.

Take any distinct addable rows with eigenvalues $x,y$. Both orders of addition are allowed and give a two-dimensional multiplicity space. In the order basis
$$
 T_1=\operatorname{diag}(x,y),\qquad T_2=PT_1P,\qquad
 T_1+T_2+P=(x+y)I.
$$
The last equation is the total Casimir difference, counting the second interaction with the first box as the full permutation. In particular $[P,T_1]\ne0$, since otherwise $P$ would have diagonal entries $y-x,x-y$ of absolute value at least two. On this space $f(T_1)$ and $f(T_2)$ are affine with slope $(f(x)-f(y))/(x-y)$. Dividing out the common nonzero commutator gives
$$
 k(x)-k(y)=
 \frac{(f(x)-f(y))^2}{x-y}
 -\frac{x-y}{4}(x+y+N/2)^2 .
$$
For three distinct rows add the three cyclic equations. The cyclic sum of the first term is $(x-y)(y-z)(x-z)$ times the square of the second divided difference $f[x,y,z]$, the leading coefficient of the quadratic interpolant. The corresponding coefficient for $t^2+Nt/2$ is one. Thus
$$
 f[x,y,z]^2=1/4 .
$$
For $x<y<z<w$,
$$
 f[x,y,w]=\frac{z-x}{w-x}f[x,y,z]+\frac{w-z}{w-x}f[y,z,w].
$$
Both weights are positive and sum to one, so consecutive triples have the same sign. Subtraction of the corresponding signed quadratic leaves constant successive slopes. This forces $E_1=\pm F/2+\ell\rho$, and the two signs are distinct modulo translation. When there are at most two addable rows every polynomial on the spectrum is affine. This is exactly the case of at most one distinct positive row length. Sufficiency, including the value of $E_2$, was proved above.

## Higher contacts, including odd orders

The [bulk vanishing and three-input Stokes identity](../fourth/variation/higher.md#2-construction-of-the-quantum-jet-coupling) use the kernel degrees and ordered multiplication. Replacing a differentiated generator by any equivariant matrix at its slot preserves both the estimates and the sewing signs. At the first remaining order $h$ set $E_h=0$ temporarily. The alternating trial $B_h$ has total Taylor degree $h$ and satisfies
$$
 \sum_{\text{cyclic inputs}}
 \big([\rho(Z(0)),B_h(X,Y)]-B_h([X,Y],Z)\big)=0 .
$$
For $A,B,z^h C$, equivariance leaves $B_h([A,B],z^h C)=0$. Thus a constant test gives zero, as used at order two. For $1\le i<h$ let $F_i(A,B)=B_h(z^{h-i}A,z^i B)$. Then $F_{h-i}(A,B)=-F_i(B,A)$ and, when positive $i,j,k$ sum to $h$,
$$
 F_k([A,B],C)+F_i([B,C],A)+F_j([C,A],B)=0 .
$$

For $h\ge4$, setting $A=B$ and $j=1$ shows by the [linear fact on commutators](../powers/README.md#1-the-two-input-contact-on-one-power) that $F_i-F_1$ is a constant matrix times $\operatorname{Tr}(AB)$ for $1\le i\le h-2$. Both $2$ and $h-2$ are in this range, so reversal makes the symmetric part of $F_1$ a trace as well. Including $h-1$ by reversal, write
$$
 F_i(A,B)=L(A,B)+W_i\operatorname{Tr}(AB),\qquad L(B,A)=-L(A,B).
$$
On the standard $\mathfrak{sl}_2$ triple $H,E_+,E_-$ the cyclic sum of $L([A,B],C)$ vanishes by $[H,E_\pm]=\pm2E_\pm$ and $[E_+,E_-]=H$. The trace three-form is nonzero there. Hence $W_i+W_j+W_k=0$. Reversal gives $W_{h-i}=-W_i$, so $W_{i+j}=W_i+W_j$ and $hW_1=0$. Only the closed alternating form $L$ remains.

### The exceptional split at order three

Here only $F_1$ enters the cyclic sum. Entry by entry, split it into an alternating and a symmetric form. The cyclic images of these two spaces are orthogonal in a real orthonormal basis of the compact form, with the Hermitian extension on complex coefficients. To see this, let $f_{ijk}$ be the completely alternating bracket tensor of that basis using the negative trace form, and $S_{ij}$ a symmetric form. Contract
$$
 f_{ij}{}^{p} S_{p l}+ f_{jl}{}^{p} S_{p i}+ f_{li}{}^{p} S_{p j}
$$
on its first two slots against $f^{ij}{}_{q}$, raising indices with that metric. The first term is the adjoint Casimir times $S_{ql}$. The other two terms are equal after exchanging $i,j$. The contraction of $f^{ij}{}_{q} f_{jl}{}^{p} S_{p i}$ is symmetric in $q,l$ by interchanging $p,i$ and using antisymmetry twice. Pairing with any alternating form therefore gives zero. The three cyclic contractions have equal inner products. Thus both parts have vanishing cyclic sum separately.

For $N\ge3$ the symmetric solution is zero. For a traceless diagonal $H$ let $\alpha_{ij}(H)=H_{ii}-H_{jj}$. Two diagonal tests and $E_{ij}$ force $S(E_{ij},H)=c_{ij}\alpha_{ij}(H)$. For distinct $i,j,k$ the triple $H,E_{ij},E_{jk}$ gives
$$
 (\alpha_{ij}-\alpha_{jk})(H) S(E_{ij},E_{jk})
 +c_{ik}(\alpha_{ij}+\alpha_{jk})(H)=0 .
$$
Independence forces every $c_{ik}=0$. One diagonal and two off-diagonal units now kill their pairing unless the units coincide or are opposite. The triple $E_{ik},E_{kj},E_{ij}$ kills a repeated unit. For an opposite pair,
$$
 S(E_{ii}-E_{jj},H)
 =-2\alpha_{ij}(H)S(E_{ij},E_{ji}).
$$
Adding along a triple of distinct labels shows all opposite-pair values coincide. The triple $E_{ij},E_{jk},E_{ki}$ gives three times this value equal to zero. This exhausts the symmetric form. For $N=2$ every irreducible is a [symmetric power](../powers/README.md), so one can translate its first derivative to zero and use the even solution there.

### Recursion and angular coefficient

The same closed alternating form remains at each positive split for every $h\ge3$. Entrywise it is a scalar Lie algebra two-cocycle on $\mathfrak{sl}_N$ with trivial coefficients, hence $L(A,B)=K_h([A,B])$ by the second Whitehead lemma. Equivalently, pairing its second argument by the trace makes the first argument a derivation by the cocycle equation, and derivations are inner. The bracket spans, so $K_h$ is unique and equivariant. The tree contact adds $-h!E_h([A,B])$ on each positive split. This gives the unique recursion
$$
 E_h=K_h/h! .
$$
For $N=2$ uniqueness also follows directly from this tree difference, once existence is known. Reflection of every undecorated odd order and uniqueness send $E_j$ to $(-1)^j E_j$ when reversing the sign of $E_1$.

The [angular insertion](../fourth/variation/higher.md#3-all-order-angular-transport) starts with $N\hbar\rho(X'(0))/(2\pi)$ because the antisymmetric cubic gives half a commutator on the line. The fixed-span change of variables makes $\hbar N E\circ\partial_z/(2\pi)$ a solution of the linearized contact equation. At a first discrepancy of order $j\ge2$ the test $zA,z^{j-1}B$ gives $-j!$ times the discrepancy applied to $[A,B]$. It therefore vanishes. This proves the same angular transport for the two lines even in the presence of odd jets.

[Crossing and scalar](crossing.md) · [Exact replay](check.py) · [Results](check.log)
