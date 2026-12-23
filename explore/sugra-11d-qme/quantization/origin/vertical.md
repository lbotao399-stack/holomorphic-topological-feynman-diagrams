# Two limits at a rank-two pencil

This is a bound on the **global image** in the [commuting normal test](toric.md). It uses regularity of the global cochain before restricting the linear matrix. At principal weight $85$, hence $T=17$, the first nonzero diagonal term cannot have
$$
                   (R,h)=(2,0),(3,1),(6,1),(6,2).
$$
Here $R$ is the total nonlinear index and $h$ counts exterior normal letters before applying the contraction $H$. In particular the test applies to coefficients with nonlinear vector ghosts.

## The leading scalar

Take a component of the ambient frame and a planar cohomology component first, as in [the normal projection](eight-pencil.md#the-normal-projection-at-arbitrary-weight), **before** applying $H_0$. The normal sector has Taylor weight $3R$, signed $Y$ count $r=T-2R$, and degree $6+h+r$, including the three support shifts. On the [commuting family](toric.md#two-insertions-on-the-normal-vectors) take a first nonzero pair $(R,m)$ in lexicographic order, where $m$ is the number of nonlinear normal fields of both parities. Polarize the coefficient on traceless diagonal directions $B_1,\ldots,B_m$ of specified positive indices summing to $R$.

Both radial identities apply at this step. The first removes every vector direction proportional to $M$ and the [extended Euler insertion](resonances.md#gluing-on-the-ordered-curve) removes the corresponding form directions. Thus with any fixed area form $\omega$ on the two-dimensional trace-zero diagonal plane the coefficient is
$$
                \Phi(M)\prod_{j=1}^m\omega(M,B_j).
$$
For any scalar projection the rational function $\Phi$ has poles only at the three lines $\lambda_i=0$ in the eigenvalue plane. Indeed locally at any invertible diagonal matrix one may choose the directions independent of $M$ and the commuting restriction is regular there. Its degree and permutation law are
$$
       \deg\Phi=r+h-2m,\qquad
       \Phi(\pi M)=\operatorname{sgn}(\pi)^{R-m}\Phi(M).
                                                                \tag{1}
$$
There are $m-h$ nonlinear form letters. For the second identity implement the permutation by a determinant-one frame change. The product of the three coordinates changes by the sign of the permutation, and the alternating area on the trace-zero plane changes by the same sign. The normal residue is invariant. By the contraction on the diagonal letters, $h+1$ distinct positive indices are needed among the $m$ letters. In particular
$$
                        h+1\le m,\qquad m+\tbinom{h+1}{2}\le R .
$$

## The axis and two horizontal variables

Write $t=y^1$, $u=y^2y^3$, $E_\perp=y^2\partial_2+y^3\partial_3$ and $C=y^2\partial_2-y^3\partial_3$. Use the divergence-free fields
$$
 D_{ij}=(j+1)t^iu^j\partial_t-\tfrac i2t^{i-1}u^j E_\perp,
 \qquad C_{ij}=t^iu^j C,\qquad i,j\ge0.
$$
The term multiplied by zero is omitted. In this notation the diagonal linear field is $\lambda D_{10}+\mu C$ and the eigenvalues are $\lambda,-\lambda/2+\mu,-\lambda/2-\mu$. Take $\mu$ invertible and work formally at $\lambda=0$. The brackets are
$$
 \begin{aligned}
 [D_{ij},D_{kl}]&=((j+1)k-(l+1)i)D_{i+k-1,j+l},\\
 [D_{ij},C_{kl}]&=((j+1)k-il)C_{i+k-1,j+l},\qquad [C_{ij},C_{kl}]=0 .
 \end{aligned}                                                  \tag{2}
$$
Use the following two subalgebras for the vector $X$ and the form vector $Y-\mu C$.

1. Use all $D_{ij}$.
2. Use $D_{i0}$ and $C_{ij}$ with $j>0$.

In both $\mu C$ commutes with the entire algebra. Let $a$ be the coefficient of $D_{00}$ in $Y$. Substitute the two horizontal shifts $s=(0,s^2,s^3)$ with $ds=-\tau$, replacing $X,Y$ by $\tau+X(y+s),Y(y+s)$. The normal constants now generate the ideal $(a,s^2,s^3)$. Indeed the two horizontal components have factors $s^2,s^3$ with units at $s=0$, and the vertical component modulo those variables is $a$. Thus one may take the two horizontal residues first, leaving support at $a=0$. This construction keeps the differential $dX=-[X,X]/2$, $dY=-[X,Y]$ on the unshifted coefficients.

Give $D_{ij},C_{ij}$ the respective torus weights $i-1-j,i-j$, the eigenvalues of the bracket with $D_{10}$. The weight on a cochain word means the sum of these labels with signed powers. The normal torus selects weight zero by Cartan insertion before substitution. Since Taylor weight minus this weight is $3j$, the sum of the $j$ labels must be $R$. The horizontal residues have weight zero for both gradings. Separate the signed form count $\sigma$ **excluding** $\mu$. The coefficient is then multiplied by $\mu^{r-\sigma}$ and the remaining supported degree is $h+2+\sigma$. Each component uses finite sums. At fixed exterior count, $R$ and $\sigma$, the total of the $i$ labels equals $R$ plus the signed count of $D$ fields. The positive-$j$ counts are bounded by $R$, so this is bounded, including in the localization at $a$. Apart from $a$ and the separated $\mu$, every even letter costs positive $i+j$. Thus the splitting also makes sense after expanding the horizontal units at $\lambda=0$.

For $\lambda$ invertible one may take the final shift along $t$ and its residue. The two shifts compose to give exactly the three-variable residue. Restrict the nonlinear toric letters to $D_{j+1,j}=(j+1)(tu)^jD_{10}$ in the first test and to $C_{jj}=(tu)^jC$ in the second. The respective values of the product of area forms are constant nonzero multiples of $\mu^m$ and $\lambda^m$. Hence a nonzero term of $\Phi$ of order $\lambda^{-q}$ requires nonzero supported groups in the two tests at counts
$$
                   \sigma_D=m-h-q,\qquad \sigma_C=2m-h-q.        \tag{3}
$$
Here $q$ may be negative. In the second test the count of $C$ fields with positive $j$ must also be exactly $m$, since (2) preserves it and the last shift does not change that count.

## The vertical puncture

On $a\ne0$ set $Y=aD_{00}+\mu C$. Retain the vector $D_{10}\,da/a$ and the vector modes of first label zero, with coefficients denoted $x_{0j}$ on $D_{0j}$ and $c_{0j}$ on $C_{0j}$ when present. Their closed coordinates are
$$
                 a^{-j-1}x_{0j},\qquad a^{-j}c_{0j}.
$$
Indeed (2) gives $d a=a x_{10}$ and $d x_{0j}=(j+1)x_{10}x_{0j}$, $d c_{0j}=j x_{10}c_{0j}$ on this substitution. The retained fields of first label zero commute. This computes cohomology on the puncture. Filter by the count of vectors and nonconstant form coefficients other than the fixed $\mu$, with $a$ in count zero. The first differential pairs all positive form modes with differentiation of a vector in $t$, since $[D_{00},D_{ij}]=iD_{i-1,j}$ and the same formula holds for $C$. The exceptions are the base differential for $a$ and precisely the vectors of first label zero. The count is bounded as above. The resulting substitution is a comparison on this first step and gives the asserted cohomology, with the additional exterior generator $da/a$.

At $R>0$ every puncture class has negative $\sigma$. For $\sigma<0$ ordinary cochains vanish, so supported cohomology in degree $h+2+\sigma$ is puncture cohomology in degree $h+1+\sigma$. Write $f=0,1$ for the degree in $da/a$. There must be $h+1-f$ exterior modes of first label zero. For the first test $\sigma_D=-R-(h+1-f)$, so the only possible negative-count cases in (3) have
$$
               q=R+m+1-f,\quad 0\le f\le\min(1,h).
$$
For $h=0$ the choice $f=1$ would leave no field carrying $R$. In the second test this gives $\sigma_C=m-h-R-1+f<0$. The $m$ required $C$ modes force $m=h+1$, $f=0$ and $\sigma_C=-R$.

To eliminate this last possibility, enlarge the second test by **all** $C_{i0}$, now also allowing $\mu$ to vary. The horizontal units and the residue argument are unchanged. Filter by the number of extra letters, counting the odd $C_{00}$ but excluding the even coefficient $\mu$. By (2) the differential preserves this number except for
$$
                       d\mu=a c_{10}-x_{00}\xi_{10},
$$
where $\xi_{10}$ is the even $C_{10}$ coefficient. This term adds one extra letter and raises $\sigma$ by one. In extra counts zero and one the selected values $-R,1-R$ are both negative, since $R\ge2$. More precisely take the quotient through one extra letter at fixed $\sigma$ minus extra count equal to $-R$. Its ordinary complex is zero, so its supported class must come from a class on the puncture in both steps together.

On that puncture restrict to $Y=aD_{00}+\mu C$, and retain only $x_{10}=da/a$, $c_{0j}$ for $j>0$ and $c_{10}$. This is a chain substitution by (2), with $d\mu=a c_{10}$ and $d(a c_{10})=0$. At extra count zero the class under consideration is a linear combination of
$$
                 \mu^{r+R}\prod_{j\in J}(a^{-j}c_{0j}),
            \qquad |J|=m,\qquad \sum_{j\in J}j=R .
$$
No $x_{00}$ or $da/a$ occurs, so the restriction preserves these classes injectively. At the next count their $\mu$ derivatives multiply the independent exterior generator $a c_{10}$. These images are linearly independent and cannot be boundaries for the count-preserving differential, whose image contains $da/a$ in every term. As $r+R=17-R\ne0$, none of the classes lifts. This rules out every term with $\sigma_D<0$.

## Ordinary ranks and the pole bound

For $\sigma_D\ge0$ the puncture vanishes, so use ordinary cochains of the first algebra. At $d=h+2$ exterior slots and $s=\sigma_D$ symmetric slots take the words of (2) with
$$
                   \sum j=R,\qquad \sum i=R+d+s .
$$
The [chain calculation](vertical.py) uses ordered exterior and weakly ordered symmetric labels. With zero-based indices $a<b$ fuse two exterior entries in the first position with sign $(-1)^{a+b}$ before sorting. For an exterior entry $a$ acting on any symmetric entry use $(-1)^{a+1}$, keeping every multiplicity. The two consecutive modular rank lower bounds at $1009$ exhaust the middle dimension in each case.

| $R$ | $h$ | $s$ | Dimension | Incoming | Outgoing |
|---:|---:|---:|---:|---:|---:|
| 2 | 0 | 0 | 7 | 1 | 6 |
| 2 | 0 | 1 | 60 | 14 | 46 |
| 2 | 0 | 2 | 208 | 58 | 150 |
| 3 | 1 | 0 | 43 | 11 | 32 |
| 3 | 1 | 1 | 342 | 113 | 229 |
| 3 | 1 | 2 | 1242 | 468 | 774 |
| 6 | 1 | 0 | 247 | 30 | 217 |
| 6 | 1 | 1 | 3720 | 698 | 3022 |
| 6 | 2 | 0 | 864 | 217 | 647 |

For each row of the next table let $q_*$ be $m-h$ minus the number of consecutive excluded values of $s$ starting at zero. By (3) all poles have $q\le q_*$, including negative bounds. Permuting the axes proves this for each eigenvalue. Thus $(\det M)^{q_*}\Phi$ is a polynomial on the trace-zero plane, of the indicated degree and sign by (1).

| $R$ | $h$ | $m$ | $q_*$ | Degree | Sign |
|---:|---:|---:|---:|---:|:---:|
| 2 | 0 | 1 | $-2$ | 5 | $-$ |
| 2 | 0 | 2 | $-1$ | 6 | $+$ |
| 3 | 1 | 2 | $-2$ | 2 | $-$ |
| 6 | 1 | 2 | $-1$ | $-1$ | $+$ |
| 6 | 1 | 3 | 0 | 0 | $-$ |
| 6 | 1 | 4 | 1 | 1 | $+$ |
| 6 | 1 | 5 | 2 | 2 | $-$ |
| 6 | 2 | 3 | 0 | 1 | $-$ |

All rows with $h>0$ vanish: alternating polynomials require the Vandermonde of degree three and there is no invariant of degree one.

## Multiplicity at the cubic resonance

For $R=2,h=0,m=1$ the [resonant brackets](companion.md#resonant-spectra) force vanishing on the six lines with spectrum $(2,1,-3)$ up to permutation. The degree-five polynomial is zero. By the normal coordinate invariance in that calculation this kills the entire linear term, also away from the diagonal nonlinear directions.

For $m=2$ the two indices are one. Near a chosen cubic resonance take $A,B$ to be the [normal lifts](resonances.md#a-normal-lie-algebra-on-a-spectral-chart) of $P^3,Q^3$. Their commutators with the varying diagonal linear field are $[M,A]=\epsilon A$, $[M,B]=-\epsilon B$, with $\epsilon$ a linear defining equation of the resonance. Their bracket is nine times the lift of $P^2Q^2$, a toric direction independent of $M$ modulo the radial direction. Take formal parameters $z,w$ and conjugate $Y=M+zA+wB$ by the vector $(zA-wB)/\epsilon$, for $\epsilon\ne0$. The first-order term cancels and the second-order term is
$$
               \tfrac12[(zA-wB)/\epsilon,zA+wB]
                       =zw[A,B]/\epsilon .
$$
At coefficient $z^2w^2$ the term linear in the fourth-order change vanishes by the preceding result. All higher nonlinear lengths require total degree at least six in $z,w$. Thus invariance identifies the coefficient of $z^2w^2$ with the quadratic value on $[A,B]$ divided by $\epsilon^2$. The original coefficient is regular at the resonance. Hence $\Phi$ vanishes to order at least two on each of the six lines. Clearing the determinant as above preserves these orders, which require degree at least twelve. This excludes the final row.

Run `python3 -IB vertical.py | cmp - vertical.log` for the [brackets, ranks and degree tests](vertical.log).
