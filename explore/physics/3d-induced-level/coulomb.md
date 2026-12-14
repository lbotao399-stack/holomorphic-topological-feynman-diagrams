# Every original current moment on the abelian tadpole

Fix even order $n\ge2$, unit source at the missing spoke and opposite
source at the root. Use the [ordered edges and density](tadpole.md).
Write $J_*$ for the current from $0$ to $1$ and $J_i$ for the
current from $i$ to the root, $1\le i\le n$. Expectations on these
currents use the positive scalar density divided by its integral.
The remaining original currents are
$$
 J_{0\to n}=1-J_*,\qquad J_{i\to i+1}=J_*-\sum_{j=1}^i J_j .
$$

**Theorem.** All polynomial moments are rational, given by the following
finite formula. Take nonnegative integers $d_i$ and $a$, set
$D=\sum_i d_i$, $p=n+1/2$, and let $(s)_k=\prod_{j=0}^{k-1}(s+j)$.
Sort $n$ independent uniform variables on $(0,1)$ into
$\tau_1<\cdots<\tau_n$. Independently take $Y$ with beta parameters
$((n-1)/2,(n+1)/2)$. Form the degree-$2D$ polynomial
$$
 \sum_{k=0}^{2D} c_k r^k
 =\mathbb E_{\tau,Y}\prod_{i=1}^n
  \big(\tau_i^2+(1-\tau_i)^2r^2+
                2r\tau_i(1-\tau_i)(1-2Y)\big)^{d_i}.             \tag{1}
$$
Then
$$
 \boxed{\displaystyle
 \mathbb E\!\left[J_*^a\prod_i J_i^{d_i}\right]
 =\frac{2\prod_i(3/2)_{d_i}}{(a+1)(p)_{D+a}}
   \sum_{k=0}^{2D} c_k
     \left[\left(\frac{n+k}2\right)_{a+1}
          -\left(\frac{n+k-1}2\right)_{a+1}\right].}             \tag{2}
$$
In particular for spokes alone use $a=0$ and evaluate (1) at $r=1$.
The bracket in (1) then reads $1-4Y\tau_i(1-\tau_i)$.
For example at $n=4$,
$$
 \mathbb E[J_*^2]=\frac{29}{99},\qquad
 \mathbb E[J_1^2J_3J_4^2]=\frac{467}{612612},\qquad
 \mathbb E[J_*J_1^2J_3J_4^2]=\frac{8597}{23279256}.
$$
Multiply by the [bare value](tadpole.md) and by the appropriate
source powers to obtain the graph integral. Explicitly a monomial
of degree $m$ at source $\lambda$ contributes
$\pi^{n/2}\lambda^{n+m} T_n$ times its mean.

The expectations in (1) need no integration. The $k$th moment of
$1-2Y$ is $(1/2)_{\lceil k/2\rceil}/(n/2)_{\lceil k/2\rceil}$
by separating the tilted symmetric density
$(1+x)(1-x^2)^{(n-3)/2}$ up to normalization.
Integrating $\tau_i$ in increasing order replaces its accumulated
power $b$ by the same power of $\tau_{i+1}$ times $i/(i+b)$,
with $\tau_{n+1}=1$ and the $n!$ simplex normalization included.
The [implementation](coulomb.py) keeps only the three current
exponents in $\tau_i,r,1-2Y$ at each step. For the spoke moments
this needs at most $(2D+1)^2(D+1)$ coefficients.

## 1. Adding the first edge before inversion

We derive an identity with a real parameter $s\ge0$ and
$r=(1+2s)^{-1/2}$. In the [position Gaussian](tadpole.md#2-a-chain-of-ordinary-newton-kernels)
take $d=n+3$, unit endpoint $e$, and a complex vector $v$ satisfying
$v\cdot v=0$ and $e\cdot v=1$, using the bilinear extension.
For example take $v=e+i e'$ with $e'$ a perpendicular real unit
vector. Move the left endpoint to $f=e+s v$, keeping the right
endpoint at $e$. The squared length $f\cdot f$ is $1+2s$.

Let $q$ be the effective conductance of the original unit-source
network, and $b_i$ the spoke conductances. The minimum energy for
the unshifted endpoint problem is $q$. Its linear change in $s$
is $2s q J_*$ by the first-edge current at unit voltage. The
quadratic coefficient is zero since every variation of the
harmonic extension has direction $v$. Equivalently these statements
follow by completion of squares and polynomial continuation of
the endpoint coordinates. For the same reason the mean of
$b_i v\cdot x_i$ is $q J_i$ also after the shift. The pair
covariances between any such insertions vanish since $v^2=0$.
Thus multiplying the Gaussian by $\prod_i(b_i v\cdot x_i)^{d_i}$
gives the original determinant factor times
$$
 q^D\prod_i J_i^{d_i}\exp(-q(1+2sJ_*)).
$$
Integrating the common conductance scale gives a factor
$\Gamma(p+D)$ in place of $\Gamma(p)$. The normalized current
expectation to be evaluated is therefore
$$
              \mathbb E\!\left[(1+2sJ_*)^{-p-D}
                              \prod_i J_i^{d_i}\right].          \tag{3}
$$

Integrating the individual conductances first gives the Newton
chain (4) in the bare proof, with additional factors
$(v\cdot x_i/|x_i|^2)^{d_i}$. Each spoke contributes
$\Gamma(3/2+d_i)/\Gamma(3/2)$. Apply inversion $x\mapsto x/|x|^2$
to the integrated variables. The Newton links at the ends now
have endpoints $y=f/(1+2s)$ and $e$, and the first link contributes
the extra factor $r^{d-2}$. At each internal vertex the Jacobian,
two Newton factors and the spoke yield the measure $d^dx/|x|$.
The insertion becomes $X(x)^{d_i}$ with $X(x)=v\cdot x$.
In particular
$$
 y\cdot y=r^2,\qquad e\cdot y=(1+r^2)/2,\qquad X(y)=r^2 .
$$
It remains to compute the ratio of this new chain to the unmarked
chain at $s=0$. Multiply the ratio by
$r^{d-2}\prod_i(3/2)_{d_i}/(p)_D$ for (3).

**Integration convention.** In these reductions with complex
arguments we integrate angles before scale or radius. We justify
this order in Section 4. In particular, no absolute bound by a
product of growing radial powers is required.

## 2. Coulomb heat kernel

Use $R=|x|$ and $A=-R\Delta$ in $\mathbb R^d$ with measure
$d^dx/R$. Write $\nu=(d-1)/2$ and
$F(z)=\sum_{k\ge0}z^k/(k!(\nu)_k)$. For $\sigma>0$ put
$$
 H_\sigma(x,y)=
 \frac{\sigma^{1-d}}{|S^{d-1}|\Gamma(d-1)}
 e^{-(R+|y|)/\sigma}
 F\left(\frac{R|y|+x\cdot y}{2\sigma^2}\right).                   \tag{4}
$$
For now both arguments are real. Direct differentiation, using
$z F''+\nu F'=F$, gives $\partial_\sigma H_\sigma=-A_x H_\sigma$.
The mass of (4) is one. Indeed on the sphere the variable
$(1+\cos\theta)/2$ has beta parameters $(\nu,\nu)$. Grouping
the powers in (4), the radius of the second variable is a gamma
variable of shape $2\nu+k$, scale $\sigma$, mixed by Poisson
weights of mean $R/\sigma$ on $k$. The average cosine at degree
$k$ is $k/(2\nu+k)$. Thus the mean second variable is $x$ and
its mean squared distance to $x$ is
$(2\nu+1)(2R\sigma+2\nu\sigma^2)$.
This proves the approximate identity, including on polynomially
bounded functions by the uniform higher moment bounds.

The integral over $\sigma>0$ is
$|x-y|^{2-d}/((d-2)|S^{d-1}|)$ for $x\ne y$. To see this, expand
$F$, substitute $1/\sigma$ and use
$(d-2)_{2k}=4^k(\nu-1/2)_k(\nu)_k$. The resulting binomial series
sums to the stated Newton power. The common factor cancels in
our ratio.

Let $D_v=v\cdot\nabla$, $E=x\cdot\nabla$, and define
$$
 V=R D_v,\qquad B=X\Delta-(d-1+2E)D_v .
$$
Directly by the product rule
$$
 [A,X]=-2V,\qquad [A,V]=B,\qquad [A,B]=0 .
$$
For example
$[R\Delta,X\Delta]=2R D_v\Delta-(X/R)(d-1+2E)\Delta$
also equals $[R\Delta,(d-1+2E)D_v]$.
The three operators $X,V,B$ commute pairwise by $v\cdot v=0$
and Jacobi. Consequently the following exact transport holds in
the first variable of (4):
$$
 H_s X H_t=(X+2sV-s^2 B)H_{s+t}.                                \tag{5}
$$
Here products of kernels are integrated against $d^dx/R$.
The identity holds also for powers and products of $X,V,B$,
by replacing $X,V,B$ with $X+2sV-s^2 B,V-s B,B$ respectively.

For details, both sides solve the heat equation with the same
initial function. One can check equality directly by integrating
$H_{s-u}$ against the proposed right side at $u$ and differentiating
for $0<u<s$. Integration by parts in the ordinary Laplacian makes
the derivative zero. The boundary at infinity vanishes by the
exponential in (4), since the series of $F$ and its derivatives
grow at most as a constant times $\exp(2\sqrt{|z|})$.
Near zero the functions and their radial derivatives stay bounded.
Indeed for $t=x\cdot e$ the actions on a function of $R,t$ are
$$
 V=X\partial_R+R\partial_t,\qquad
 B=X(\partial_t^2-\partial_R^2)-(d-1+2R\partial_R+2t\partial_t)
                                        \partial_t ,
$$
and powers of $X$ commute with both operators. Thus no singular
powers of $R$ are introduced. Taking the endpoints of the $u$
interval uses the approximate identity just proved. This argument
also gives the semigroup property without an insertion.
For a complex first endpoint with positive bilinear length the
identities follow by analytic continuation at fixed heat times.
Indeed the kernels are analytic in a complex neighbourhood of
each real nonzero first argument, with the positive square root.
Along $e+s v$ and its inverse the squared lengths stay positive
for real $s\ge0$, and the decay estimate above is uniform on
compact subsets of that continuation path.

## 3. The shifted endpoint

Use heat times $\sigma_i>0$ on the $n+1$ links. Put
$\sigma=\sum_i\sigma_i$, $u=1/\sigma$ and
$\tau_i=(\sigma_1+\cdots+\sigma_i)/\sigma$.
Their measure gives $\sigma^n d\sigma$ times ordinary
ordered-simplex measure, which upon normalization gives the
sorted uniform variables of (1). Transport all insertions to the
first variable. They give the product of
$$
                (X+2\tau_i V/u-\tau_i^2 B/u^2)^{d_i}
$$
acting on $H_\sigma(x,e)$. Taking $s=\sigma,t=0$ in (5) gives
$(X+2V/u-B/u^2) H_\sigma(x,e)=H_\sigma(x,e)$ since $X(e)=1$.
This limit follows by the approximate identity, or directly from
(4). Because the operators commute, substitute $B/u^2=X+2V/u-1$
within the entire product.

To compute powers of $V/u$ use a formal parameter $z$.
Under $\exp(zV/u)$ the variables $R,t=x\cdot e$ become
$$
 R+zX/u,\qquad t+zR/u+z^2X/(2u^2)
$$
with $X$ fixed. At $x=y$ the argument of $F$ in (4) becomes
$((u(1+r)+zr)/2)^2$. Use the elementary identity
$$
 F(w^2/4)=\mathbb E[e^{w Z}],
$$
where $Z$ is the first coordinate of a uniform unit vector in
$\mathbb R^{d-1}$. Its even moments are
$(1/2)_k/(\nu)_k$ and its odd moments vanish. Thus the transported
kernel at $y$ is, up to the common factor
$\sigma^{1-d}/(|S^{d-1}|\Gamma(d-1))$,
$$
 \mathbb E\left[
   \exp\{-u(1+r)(1-Z)+z(rZ-r^2)\}\right].
$$
Taking coefficients replaces $V/u$ by $rZ-r^2$, while $X=r^2$.
Each insertion is now exactly the corresponding factor in (1)
with $Z$ in place of $1-2Y$.

Since $d=n+3$, the scale measure after including (4) becomes
$du$. Integration of the exponential gives $1/((1+r)(1-Z))$.
This is integrable because $(1-Z)/2$ has beta parameters
$((n+1)/2,(n+1)/2)$ with $n\ge2$.
Dividing by the unshifted value leaves the factor $2/(1+r)$,
and weighting the law by $(1-Z)^{-1}$ gives precisely
$Z=1-2Y$ with the beta variable of (1).
We have proved
$$
 \mathbb E\!\left[
   (1+2s J_*)^{-p-D}\prod_i J_i^{d_i}\right]
  =\frac{\prod_i(3/2)_{d_i}}{(p)_D}\,
       \frac{2r^{n+1}}{1+r}\sum_k c_k r^k .                       \tag{6}
$$
All currents are bounded by one on the positive graph, so either
side has an ordinary Taylor series at zero. Using
$2r^{n+1+k}/(1+r)=(r^{n-1+k}-r^{n+k})/s$, extracting the
coefficient of $s^a$ proves (2).

## 4. Positivity and the order of integration

Here the bilinear squared length is used also for complex vectors.
The argument does not interchange the absolute value of a complex
marked Newton kernel with its radial integrals.

At fixed conductances the Gaussian integral in Section 1 converges
absolutely in the real variables even for the shifted endpoint.
At fixed positive radii, expand each angular exponential as a series
in the dot product of its two endpoints. All coefficients are
nonnegative and the series converge absolutely on the spheres.
Multiplying by the prescribed powers of $v\cdot x_i$ and averaging
over the internal spheres gives a nonnegative real number for every
term. Indeed even sphere moments are positive multiples of the
sum over pairings, and odd moments vanish. The unpaired vectors
at the ends of the contraction chains belong to $\{e,f,v\}$.
All their mutual bilinear products are real and nonnegative,
including $v\cdot v=0$. Closed chains contribute $d$. The same
argument holds with $y=f/(1+2s)$ in place of $f$.

Thus Tonelli applies **after angular integration** to each
conductance and radial integral and to the sum over dot-product
powers. In particular for squared radii $R^2,S^2$ and dot product
$w$ one may use the coefficients of the formal binomial expansion
of $(R^2+S^2-2w)^{-(d-2)/2}$ about $w=0$, obtained term by term
from the link conductance integral. Inversion acts on these same
coefficients: the squared radius inverts and each dot product
acquires the reciprocal squared radii of both endpoints. The
overall factors agree with the ordinary Newton inversion law
since $R^2+S^2$ acquires the same factor as $w$. This proves the
inversion step even where a pointwise complex angular series
would have exceeded its convergence circle.

Finally (4) also expands in dot-product powers with nonnegative
coefficients. Its time integral has the same coefficients as
the Newton binomial series, apart from the common constant, by
the calculation in Section 2 in a neighbourhood of $w=0$.
The angular averages of its products therefore allow Tonelli
in exactly the same way. For each fixed list of positive heat
times all integrations over the intermediate positions converge
absolutely. For real neighbouring positions the exponential bound
from (4) includes
$\exp(-(\sqrt R-\sqrt S)^2/\sigma_i)$.
At the shifted first endpoint one instead has
$\exp((-R+O(\sqrt R))/\sigma_1)$ as the first radius increases.
Together these bounds give exponential decay in the sum of
the intermediate radii at fixed times by the positive definite
Dirichlet form on the square roots of the radii. This justifies
the ordered heat composition. All remaining integrals are the
finite beta and simplex integrals of Section 3.

## Reproduction

For an edge list with repeats in the [original orientation](tadpole.md#1-conditioning-at-the-unspoked-vertex)
use `all_edges(n,edges)`. For the spokes and first path edge only
use `moment(ds,path)` with the $n$ exponents in order and the
power of $J_*$ last.

The [script](coulomb.py) also evaluates (5) by literal
differentiation before using the endpoint shift of Section 3.
For $s=0$ the resulting entries in the variable $u$ are linear
combinations of $u^k e^{-2u}F^{(j)}(u^2)$ with $0\le k\le j$.
In this sentence $s$ denotes the parameter of (3). Gauss summation
after expanding $F$ gives the ratios to the basic entry $k=j=0$,
$$
 \frac{k!}{2^k}\,
 \frac{2^{2j-k}(\nu-3/2)_{j-k}}{(2\nu-2)_{2j-k}} .
$$
The [receipt](coulomb.json) compares 823 spoke moments to this
differentiated form. It checks current conservation and reflection
with up to three first-edge powers, and recovers all 55
[original-edge moments](../../taxonomy/higher-order-completion/tadpole_all_edges.json)
at order four through total marking degree two. Sample rows list
the spoke exponents followed by the four values $a=0,1,2,3$.

~~~sh
python3 -B coulomb.py | cmp - coulomb.json
~~~
