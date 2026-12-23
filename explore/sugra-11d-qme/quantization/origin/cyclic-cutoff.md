# A uniform bound on exceptional distinct spectra

Consider the [normal comparison](resonances.md#a-normal-lie-algebra-on-a-spectral-chart) near a distinct spectrum proportional to $(N-l,-N,l)$, with $N\ge3$, $0<l<N$ and $\gcd(l,N)=1$. In the ordinary charge-zero complex of positive normal index $R$, including its direct summand $\ker H$, **the cohomology is torsion-free in the spectral parameter whenever**
$$
                              R<2N-2.                            \tag{1}
$$
This holds in every exterior degree. Thus a global supported obstruction at order $k$ which vanishes on the nonresonant open also vanishes on the enlarged open obtained by including **all distinct spectra with $N>k/2$**. This statement includes gluing. It leaves the smaller values of $N$ and the repeated roots.

## The charge filtration

Use the [auxiliary Hamiltonians](resonances.md#a-normal-lie-algebra-on-a-spectral-chart). Put $d=N-2$. The monomial $P^iQ^j$ with $i+j\ge3$ has weight $i+j-2$ and integer charge $(i-j)/N$. The sum of weights is $2R$ and the sum of charges zero. In the generic fibre the cohomology is given by the toric words, as the other letters are in linear pairs. At the special point the linear commutator vanishes. We compute the dual chains there. Even slots are symmetric form fields and odd slots are exterior vector fields. Fuse two odd slots by their bracket, and an odd and an even slot by the adjoint action, with the exterior permutation signs. Use the common sign in which the first two odd slots fuse to their bracket.

Filter the chains by the total positive charge $q$. No bracket raises it. The cost of a letter of charge $c\ne0$ is at least $|c|d$. For $d\ge2$ and $R\le2d+1$ this leaves $q=0,1,2$. The term $q=0$ consists of the toric words with zero internal boundary. For $d=1$ and $R=1,2,3$ use the [finite calculation](cyclic-cutoff.py) below.

## One pair

At $q=1$ the charged slots are
$$
          A_i=P^{N+i}Q^i,\qquad B_j=P^jQ^{N+j},\qquad i,j\ge0 .
$$
Encode their indices by $x^i y^j$, and their odd status by exterior letters $a,b$, respectively. Thus $a$ alone represents an odd $A_i$ and an even $B_j$, and $ab$ represents two odd slots. Write $z_j,u_j$ for the even and odd toric slots $(PQ)^{j+1}$, $j\ge1$. These are chain variables in this calculation. The residual index $R-d$ counts $x,y$ with weight one and $z_j,u_j$ with weight $j$. The flags $a,b$ have weight zero.

Divide the chain boundary by $N$. The part preserving $q$ is
$$
 \sum_{j\ge1}(j+1)\left((y^j-x^j)\partial_{u_j}
                    +(x^j\partial_a-y^j\partial_b)\partial_{z_j}\right).
                                                                    \tag{2}
$$
Indeed $[(PQ)^{j+1},A_i]=-N(j+1)A_{i+j}$ and the $B_i$ bracket has the opposite sign. The part reducing $q$ fuses $A_i,B_j$. With $n=i+j$ and $c_n=N+n$ it sends the monomial $x^iy^j$ times $1,a,b,ab$ respectively to
$$
                  0,\quad c_n z_{d+n},\quad -c_n z_{d+n},
                       \quad c_n u_{d+n}.                          \tag{3}
$$
The flags are placed before the toric exterior factors.

Use $f=a$, $e=a+b$, $\alpha_j=(j+1)/2$, $\Theta_j=(x^j-y^j)/(x-y)$ and, for $j\ge2$,
$$
    Z_j=z_j-\alpha_j x^{j-1}z_1,\qquad
    U_j=u_j-\alpha_j\Theta_j u_1,\qquad
    V=\partial_{z_1}+\sum_{j\ge2}\alpha_j y\Theta_{j-1}\partial_{Z_j}.
$$
In the new variables (2) becomes
$$
       2(y-x)\partial_{u_1}+2x\partial_f\partial_{z_1}
                                +2(x-y)\partial_e V.
$$
Multiplication of representatives by the operator $1+u_1\partial_e V$ intertwines the sum of the first two terms with this full differential. In fact its nonconstant term squares to zero and its commutator with $2(y-x)\partial_{u_1}$ cancels the last summand. First set $y=x$, $u_1=0$ by the regular multiplication $y-x$, then take homology of $2x\partial_f\partial_{z_1}$. Equivalently separate $y-x$ as an independent polynomial variable. Put
$$
       L=\mathbb C[Z_j:j\ge2]\otimes\Lambda(U_j:j\ge2)
                                       \otimes\Lambda(e).
$$
The result has two parts
$$
               \mathbb C[z_1] L,\qquad f\,\mathbb C[x] L .         \tag{4}
$$
They have the same dimension at each residual index, counting all exterior degrees. Representatives use the displayed intertwiner. By (3) the first part maps to zero. Indeed $a+b$ maps to zero and its correction has no charged odd slot.

The map (3) from the second part of (4) to the toric words is injective for $R-d\le d+1$. To see this use $x^n$ and write $f$ or $fe$ first. In the image with no slot of index one the leading letter is $c_n z_{d+n}$ or $c_n u_{d+n}$ respectively, followed by the original $Z_j,U_j$ with capitals removed. All corrections contain $z_1$ or $u_1$. Thus a word with every $j<d$ in its remaining slots is recovered from its unique letter of index at least $d$. The remaining cases have a single further letter with $j\ge d$. Directly from the intertwiner and (3), after the common $x^n$ their four images are
$$
\begin{array}{c|l}
 f Z_j&c_n z_{d+n}z_j-\alpha_j c_{n+j-1} z_{d+n+j-1}z_1\\
 f U_j&c_n z_{d+n}u_j-j\alpha_j c_{n+j-1} z_{d+n+j-1}u_1\\
 fe Z_j&c_n u_{d+n}z_j-\alpha_j c_{n+j-1} u_{d+n+j-1}z_1
                       +(j-1)\alpha_j c_{n+j-1} z_{d+n+j-1}u_1\\
 fe U_j&c_n u_{d+n}u_j-j\alpha_j c_{n+j-1} u_{d+n+j-1}u_1 .
\end{array}
$$
At $(n,j)=(0,d)$ the first and last rows are nonzero, and the middle rows are independent by the coefficient of $u_{2d-1}z_1$. At residual index $d+1$ take $(n,j)=(0,d+1),(1,d)$ in that order in each row. In the first and last rows use the output pairs $z_d z_{d+1},z_{2d}z_1$ and $u_d u_{d+1},u_{2d}u_1$. For the two middle rows together use $z_d u_{d+1},z_{d+1}u_d,z_{2d}u_1,u_{2d}z_1$. The three determinants are
$$
  2(d+1)(d+2),\qquad -(d+1)^2(d+2)(2d+3),\qquad
               2(d+1)^3(d+2)^2(2d+3).
$$
This proves injectivity. Consequently the map from charge one to charge zero on the internal homology has rank half the total charge-one dimension on that page.

## Charge two

Only $R=2d,2d+1$ require this step. For this chain calculation put
$$
 A=A_0,\quad B=B_0,\quad E=A_1,\quad F=B_1,\quad
 C=P^{2N},\quad D=Q^{2N},\quad H_1=(PQ)^2 .
$$
Use $H$ for $H_1$ in the code. Each label can be even or odd, with at most one odd occurrence of any given label. The occupation lists are
$$
\begin{array}{c|l}
 R=2d & AABB\\
 R=2d+1 & AABBH_1,\ AEBB,\ AABF,\ CBB,\ DAA.
\end{array}
$$
Combining two letters of charge one into one letter of charge two costs two additional weight units. The same holds for negative charges. Every positive shift of a charged index also costs two, as does the first toric letter. Up to skew symmetry the internal brackets divided by $N$ are
$$
 [H_1,A]=-2E,\qquad [H_1,B]=2F,\qquad [A,E]=C,\qquad [B,F]=-D .
$$

By (4) the projection onto its first part takes $x=y=0$, $a=0$, $b=e$, $u_1=0$ in the charge-one output. This is a chain map to zero differential, including before the change of variables. Formula (3) shows that the second part of (4) cannot occur in the homology image from charge two, by injectivity and the square-zero boundary. In the projection only the additional brackets $[A,B]$, $[A,F]$, $[E,B]$ contribute. They give the labels of indices $d,d+1,d+1$ respectively. The two output types are rescaled by the units $c_0,c_1$ in the rank calculation. A bracket of $C$ with $B$, or of $D$ with $A$, has positive remaining charged index and is killed by the projection.

Write $I$ for the internal matrix on charge two and $J$ for the additional projected matrix. The [exact ranks](cyclic-cutoff.log) are
$$
\begin{array}{c|rrr|r}
 R&\dim&\operatorname{rank}I&\operatorname{rank}(I,J)&
                   \operatorname{rank}(J|_{\ker I})\\\hline
 2d&4&0&2&2\\
 2d+1&32&14&16&2 .
\end{array}
$$
In both cases $JI=0$ and the last column is half the internal homology dimension. Here $(I,J)$ denotes stacking the two matrices.

## The ranks and the supported image

Take the internal homology first. The differential lowering $q$ by one now has rank equal to half the sum of the dimensions in charges one and two. Its two images are in distinct charges. The total remaining dimension is exactly that of the toric words. Every further differential can only lower it. On the other hand specialization of the free chain modules cannot decrease total cohomology dimension, which in the generic fibre is the toric dimension. Thus the ranks of all differentials at this point equal their generic ranks. The same applies to the summand $\ker H$ by the [two projectors](resonances.md#positive-weights-and-the-plane-constant). A generic-rank minor which is a unit at the point excludes torsion there. At $N=3$ the nonzero outgoing ranks on $\ker H$ for $R=1,2,3$ are respectively $(1),(4,1),(13,7)$, obtained directly modulo $1009$ and equal to the generic ranks. This covers (1).

For the global statement use principal weight $5T$, degree $T+12$, $T=2k-3$, $k\ge7$. By the [normal projection](eight-pencil.md#the-normal-projection-at-arbitrary-weight), $1\le R\le k-2$ on the image at positive index. The zero index is absent by the [linear test](planar-low.md). When $N>k/2$, (1) holds throughout this range. Hence zero restriction to the generic family implies zero in every detecting summand on the full chart, by the supported [all-jet comparison](generic.md#comparison-with-all-jets) and [injection at zero plane constant](generic.md#forgetting-the-plane-support-in-positive-index). This includes every frame degree. No extension of a chosen primitive by density is being used.

For descent retain the finitely many new points on the ordered, determinant-normalized curve with the cutoff $5T+50$. In the preceding degree $T+11$ index zero has plane degree at most five. At positive index the two plane translations give $R\le T+1$, hence the filtration by $(R,m)$ in the [ordered interpolation](resonances.md#gluing-on-the-ordered-curve) is finite. The changes of diagonal representative are units on each quotient, and each chart image contains all generic sections vanishing to sufficiently high order at its added point. Prescribing finite pole parts and jets at those points gives the same surjective difference map in degree $T+11$. This proves vanishing on their union with the nonresonant open. Trace descends the ordering and normalization.

Run `python3 -IB cyclic-cutoff.py | cmp - cyclic-cutoff.log` here. The determinant checks interpolate polynomials of degree at most twelve on thirteen distinct integers. The two small matrices use all exterior assignments and retain symmetric multiplicities.
