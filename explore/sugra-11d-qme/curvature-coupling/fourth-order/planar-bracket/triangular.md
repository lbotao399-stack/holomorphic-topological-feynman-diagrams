# Classical M2 charge and the invariant Calogero–Moser orbit

In the [line parameters](triality.md), take $\epsilon_1=h$, $\epsilon_2=\beta\ne0$, $\epsilon_3=-\beta-h$. Rescale the modes by $h$ as in the [maximal-length bracket](highest.md). Then
$$
 \left.\sigma_2\right|_{h=0}=\beta^2,\qquad
 \left.\frac{\sigma_3}{h}\right|_{h=0}=-\beta^2 .
$$
A single $\epsilon_1$-line has $t_{0,0}=1/\epsilon_1$ before rescaling. For additive charge $N$ the rescaled central value is $c=N$. The following is a classical Poisson realization at that charge. It makes no assertion about a finite-$h$ module or uniqueness of a quantum vacuum.

## Matrix realization

Take two $N$ by $N$ matrices $X,Y$, a column $u$ and a row $v$, with canonical brackets
$$
 \{X^i{}_j,Y^l{}_m\}=\delta^i_m\delta^l_j,\qquad
 \{u^i,v_j\}=\delta^i_j .
$$
All other generator pairs vanish up to skew symmetry. For simultaneous change of basis the moment equation and invariant functions are
$$
 [X,Y]+uv=\beta\,1_N,\qquad
 t_{m,n}\longmapsto \operatorname{tr}\operatorname{Sym}(X^mY^n),
$$
where $\operatorname{Sym}$ averages all distinct word orders. Take the quotient by $GL_N$. The Hamiltonian $\operatorname{tr}\xi([X,Y]+uv)$ acts by $[\xi,X],[\xi,Y],\xi u,-v\xi$ with the Hamiltonian in the second bracket slot.

Trace differentiation removes a letter and cyclically rotates the others, leaving uniform symmetric order. Thus degree at most two modes act exactly as the [defining relations](comparison.md#which-algebra) require. For $n\ge3$, write $L=n-1$ and $A_j=\operatorname{tr}XY^jXY^{L-j}$. Then
$$
 \{\operatorname{tr}X^3,\operatorname{tr}Y^n\}=3n A_0,\qquad
 \operatorname{tr}\operatorname{Sym}(X^2Y^L)
  =\frac1{L+1}\sum_{\substack{0\le j\le L\\\mathrm{cyclic\ gaps}}}A_j .
$$
Multiplication of the moment equation by $Y^j$ and tracing gives $vY^j u=\beta\operatorname{tr}Y^j$. Therefore
$$
\begin{aligned}
 A_{j+2}-2A_{j+1}+A_j
 &=-\operatorname{tr}[X,Y]Y^j[X,Y]Y^{L-2-j}\\
 &=\beta^2\left(\operatorname{tr}Y^{L-2}
               -\operatorname{tr}Y^j\operatorname{tr}Y^{L-2-j}\right).
\end{aligned}
$$
Multiply by $(j+1)(L-1-j)/2$ and sum from $0$ to $L-2$. The left side telescopes to $(L+1)A_0-\sum_{\mathrm{cyclic\ gaps}\ j=0}^{L}A_j$ since $A_L=A_0$. The weights sum to $n(n-1)(n-2)/12$. Hence
$$
 \{t_{3,0},t_{0,n}\}
 =3n t_{2,n-1}+\frac{\beta^2}4n(n-1)(n-2)t_{0,n-3}
 -\frac{3\beta^2}2
 \sum_{\substack{0\le j\le n-3\\\mathrm{mode\ splits}}}
 (j+1)(n-2-j)t_{0,j}t_{0,n-3-j}.
$$
This is the cubic seed with $\eta=-\beta^2$. The quadratic actions and Jacobi determine every remaining bracket by the [same recursion](highest.md#jacobi-by-angular-transport).

## Rank obstruction

Tracing gives $vu=\beta N$, so $uv/(\beta N)$ is a rank-one projector. On a common invariant subspace for $X,Y$ its restriction has rank zero or one. Taking the trace of the moment equation on that subspace gives dimension zero or $N$. In particular $u$ is cyclic and $v$ cocyclic. The framed stabilizer is trivial. The derivative of the moment map is onto, since its dual kernel consists of infinitesimal stabilizers by nondegeneracy of the unreduced symplectic form. Independent words applied to $u$ supply a local basis and a quotient chart. The reduced dimension is $2N^2+2N-N^2-N^2=2N$.

Let $SL_2$ act on the pair $(X,Y)$ as a doublet. At a fixed orbit all positive symmetric moments vanish, since a homogeneous invariant polynomial of positive degree in a doublet is zero. For odd degree $d=2M-1$, [the central formula](highest.md#central-coefficients-and-degenerations) becomes
$$
 \left.\{t_{d,0},t_{0,d}\}\right|_{N}
 =\frac{d!N\beta^{2M-2}}{4^{M-1}}
 \prod_{j=1}^{M-1}\left(1-\frac{2N}{j(j+1)}\right).
$$
An infinite sequence of nonzero blocks is impossible in dimension $2N$. For $N>0$ a fixed orbit thus requires
$$
 N=\frac{k(k+1)}2,\qquad k\in\mathbb Z_{>0}.
$$
Then degrees $1,3,\ldots,2k-1$ give independent local coordinates at the orbit since their bracket matrix has rank $k(k+1)=2N$. The corresponding tangent representation is the sum of the odd symmetric powers of the doublet up to $2k-1$.

## Existence and uniqueness

At this charge take the space of polynomials in $z,w$ of total degree below $k$, with multiplication truncated at degree $k$. On degree $l$ put
$$
 X=z+b_l\partial_w,\qquad Y=w-b_l\partial_z,\qquad
 b_l=\beta\left(\frac12-\frac{N}{l(l+1)}\right)\quad(1\le l\le k).
$$
The derivative part is zero on constants, and $b_k=0$ treats the upper truncation. With $\Pi_0$ the projector to constants, direct commutation gives
$$
 [X,Y]|_l=\big((l+2)b_{l+1}-l b_l\big)1|_l,\qquad
 [X,Y]=\beta(1_N-N\Pi_0).
$$
Here $l b_l=0$ at $l=0$. Taking $u=1$, $v=\beta N\,\operatorname{ev}_0$ solves the equation. Multiplication by $(z,w)$ and the derivative pair $(\partial_w,-\partial_z)$ transform as the same doublet, and the framing is invariant. This gives a fixed orbit.

To prove uniqueness, $\operatorname{tr}\big([X,Y]\,(sX+tY)^d\big)=0$ by cyclicity, since $[X,Y]$ is a scalar multiple of a commutator with $sX+tY$ when $(s,t)\ne(0,0)$. The moment equation gives
$$
 v(sX+tY)^d u=\beta\operatorname{tr}(sX+tY)^d.
$$
Thus all symmetric framed moments are fixed. Interchanging adjacent letters in a framed word changes its value by
$$
 vA(XY-YX)Bu=\beta vABu-(vAu)(vBu)
$$
for shorter words $A,B$. Induction determines every framed moment. Two solutions with those moments are conjugate. The map $W(X,Y)u\mapsto W(X',Y')u'$ respects linear relations by pairing with every $v'V(X',Y')$ and using cocyclicity. It is invertible by cyclicity and intertwines the matrices and framing. This proves the claim also for any orbit at which all positive symmetric moments vanish.

Run `python3 -IB triangular.py | cmp - triangular.log` with python-flint. The [replay](triangular.py) checks the entire bracket matrix through the first zero odd block at charges $1,3,6,10,15,21$. It also compares the canonical matrix bracket with the Yangian recursion on every distinct pair of positive modes through degree seven at diagonal-$Y$ points of charges one through six.
