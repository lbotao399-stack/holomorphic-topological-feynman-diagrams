# From the finite Bethe equations to the local pair measure

**[P]** Use (2)–(11) of [the universal orbit](universal.md).
The aim is the limit of the handle at the actual finite saddle
of (5). In particular the mesh, the distance to a matter pole
and the size of the logarithmic determinant are not assumed.

## An upper bound before taking the saddle

Take trial $t_j=S s_j$ at the midpoints in cumulative
probability of $r(s)\,ds$. Each interval of unscaled length
$l$ contains at most $1+R l\sup r$ points. For a fixed
$0<\epsilon<1$ use $y_j=Y_\epsilon(s_j)$, where
$Y_\epsilon=(1-\epsilon)Y$. On the interior, for any fixed
$a_1<a_2$, the number of points with
$a_1<t_j-t_l<a_2$ divided by $R$ tends to
$(a_2-a_1)r(s)$ as $s_j\to s$. This follows by integrating
$r$ over the corresponding interval with counting error
at most two. The bound on counts and the exponential tails
of $U,U_b$ give

$$
 \frac W{NR}\longrightarrow
 \int\left[r(\lambda s^2/2+2\kappa sY_\epsilon)
            +r^2 A(2Y_\epsilon)\right]ds,\qquad
 \frac{\partial_{y_j}W}{R}\longrightarrow
 2\kappa s-8\pi r(s)Y_\epsilon(s)=2\epsilon\kappa s .
$$

The gradient limit is uniform on compact interior intervals,
and the scaled gradient is bounded on the whole trial set
at fixed $\epsilon$. By concavity, maximizing over all $y$
increases $W$ by at most $\pi/2$ times the sum of the absolute
gradient components. First take the rank limit, then
$\epsilon\downarrow0$. The limsup of the saddle value
divided by $NR$ is at most $V$.

## A lower bound resolving separations of order one

Now take the finite saddle and write $s_j=t_j/S$. Define
its probability measure $\nu_N$ and ordered pair measure
$M_N$ by

$$
 \nu_N=\frac1N\sum_{\substack{1\le j\le N\\\mathrm{colours}}}
 \delta_{s_j},\qquad
 M_N=\frac1{NR}
 \sum_{\substack{1\le j,l\le N\\\mathrm{colour\ pairs}}}
 \delta_{(s_j,t_j-t_l)} .
$$

The trial $y_j=(\pi/8)\operatorname{sgn}t_j$ bounds the
second moment of $\nu_N$ if $\lambda>0$, and the absolute
first moment if $\lambda=0$. At $y=0$, $U(1,0)>0$ bounds
the sum of squared counts in unit $t$ bins by $CNR$ for
a uniform constant $C$. By Cauchy–Schwarz the mass of $M_N$
in **every** unit interval of separations is uniformly bounded,
using at most three relative bin shifts. Along a subsequence
take $\nu_N$ weakly to $\nu$ and $M_N$ vaguely to $M$, keeping
both infinities of the first coordinate in the compactification.
Thus mass at large $|s|$ is retained in $M$. There is no such
mass for $\nu$ by the moment bound. The limit $M$ is even in
its separation variable since exchanging $j,l$ moves $s_j$
by at most $|t_j-t_l|/S$.

For any fixed $l>0$ let $T_l(a)=(l-|a|)_+$ denote the overlap
of two intervals of length $l$. The moving density

$$
 f_{N,l}(s)=\frac{\#\{j:|t_j-Ss|<l/2\}}{Rl}
$$

converges as a measure to $\nu$. For continuous $\phi$ on
the compactified position line, uniform continuity and
the bin bound give

$$
 l^2\int \phi f_{N,l}^2\,ds
 =\int \phi(s)T_l(a)\,dM_N(s,a)+o(1).
$$

In particular $f_{N,l}$ is bounded in $L^2$, so
$\nu=f\,ds$ with $f\in L^2$ and the convergence is weak
in $L^2$. Lower semicontinuity for every $\phi\ge0$ proves
that the following measure in $s$ is nonnegative for each $l$,

$$
 E_l(ds)=\int T_l(a)\,M(ds,da)-l^2 f(s)^2\,ds .
\tag{1}
$$

For a continuous test angle $B(s)$ on the compactified
line, strictly inside the strip, put $y_j=B(s_j)$ at the
saddle positions. Replacing $y_j+y_l$ by $2B(s_j)$ in the
pair integral gives vanishing error after division by $NR$,
by the unit-bin bound, uniform continuity and exponential
decay. By (4) of [the finite equations](universal.md),

$$
 U(|a|,b)=\int_0^\infty T_l(a)\,U_{aa}(l,b)\,dl .
$$

Thus the lower limit of the saddle value divided by $NR$
is at least

$$
 \int\left[f(\lambda s^2/2+2\kappa s B)+f^2 A(2B)\right]ds
 +\int_0^\infty dl\int U_{aa}(l,2B(s))\,E_l(ds)
\tag{2}
$$

for $B=Y_\epsilon$. The last term is nonnegative. The
one-body bound here uses nonnegative potentials with the
term $-hy_j^2/(2R)$ tending uniformly to zero.

## Equality and the local law

Discard the last term in (2) and send $\epsilon\downarrow0$.
Subtract $V$ and use (11) of [the evaluation](universal.md).
The difference is

$$
 \int A(2Y)(f-r)^2\,ds+
 \int_{|s|>z/2} f(s)
 \left[\lambda s^2/2+2\kappa sY-\pi\mu/2\right]ds .
$$

The bracket is strictly positive outside the support,
and $A(2Y)>0$ in its interior. Hence $f=r$ and $W/(NR)\to V$.
Moreover the absolute first moment when $\lambda=0$ and the
second moment when $\lambda>0$ converge. Indeed any excess
moment escaping to infinity adds a strictly positive
multiple of it to (2) for every $0<\epsilon<1/2$, uniformly
in $\epsilon$. This follows from the quadratic term in
the latter case and $2\kappa sY_\epsilon$ in the former.

With $f=r$ the first integral of (2) is exactly
$V-4\pi\epsilon^2\int r^2Y^2\,ds$. On any compact subinterval
of $0<l<\infty$, (4) gives $U_{aa}(l,2Y_\epsilon)\ge c\epsilon$
for a constant $c>0$ independent of $s,\epsilon$.
Dividing by $\epsilon$ and taking the limit gives $E_l=0$
for almost every $l$, hence every $l$ by continuity on
compact $l$ intervals. The derivative from the right of
$T_l$ in $l$ is $\mathbf1_{|a|\le l}$. By evenness, (1) gives

$$
 \boxed{\qquad M(ds,da)=r(s)^2\,ds\,da .\qquad}
\tag{3}
$$

This includes absence of escaping pair mass at bounded
separations. The argument applies to every subsequence.

## The two angles

Set $e_j=y_j-Y(s_j)$ at the saddle. Equation (3) gives
$W(t,Y)/(NR)\to V$ even at the endpoint values of $Y$,
by continuity and the exponential bound on $U$.
On a compact interval of the support interior and for
$|t_j-t_l|\le L$ with $L$ fixed, (4) bounds $-U_{bb}$
strictly below by a positive constant on the first half
of the segment from the trial angles to the saddle.
Use the concavity deficit from the tangent at the saddle,
where the full gradient in $y$ vanishes. Every term gives a
nonnegative deficit, and the indicated pairs give at least
a constant times $(e_j+e_l)^2$. Their sum is therefore
$o(NR)$.

In each unit bin with count $n$ the sum of these squares
over its ordered pairs equals

$$
 2n\sum_{\substack{j\\\mathrm{bin}}}e_j^2+
 2\left(\sum_{\substack{j\\\mathrm{bin}}}e_j\right)^2 .
$$

The interior bins therefore give a total $o(NR)$ for the first term.
By Cauchy–Schwarz, summing $|e_j|$ over all these colours
costs at most the square root of that bound times the square
root of the number of bins, which is bounded by $C\sqrt S$
for the latter factor. This gives $o(N)$. For ordered pairs
within a fixed number of bins, apply Cauchy–Schwarz to the
sequence of counts and the sequence of bin sums of $|e_j|$.
Their squared norms are bounded respectively by $CNR$ and
$o(NR)$. Thus the pair sum of $|e_j|+|e_l|$ is $o(NR)$.
First shrink the compact interval away from its ends by one
bin if necessary. Exhaust the support interior using (3) and
$\nu=r\,ds$. This proves joint convergence for the two
angles as asserted in [the handle formula](universal.md).

## Excluding hidden pole contributions

Write $a_{jl}=t_j-t_l$, $b_{jl}=y_j+y_l$ and
$P(a,b)=\operatorname{Im}\theta(a+i b)$. The imaginary
part of (3) of [the finite equations](universal.md)
multiplied by $y_j$ gives exactly

$$
 \frac1{2NR}
 \sum_{\substack{1\le j,l\le N\\\mathrm{colour\ pairs}}}
 b_{jl}P(a_{jl},b_{jl})
 =
 \frac1{NR}\sum_{\substack{1\le j\le N\\\mathrm{colours}}}
 (k t_j y_j-h y_j^2/2)
 \ \longrightarrow\ \kappa\int s rY\,ds .
\tag{4}
$$

All pair terms on the left are nonnegative. At interior
angles $\int_{\mathbb R}P(a,b)\,da=-A'(b)=2\pi b$.
The integral against (3) including the factor $1/2$ therefore
gives $4\pi\int r^2Y^2\,ds$, exactly the right side by (11)
of [the evaluation](universal.md). Hence truncating away
from the poles and then removing the truncation exhausts
the entire sum in the limit. More explicitly, compactly
supported continuous minorants away from the poles recover
arbitrarily close to the limiting integral. Their complements
in the nonnegative sum have arbitrarily small upper limits.

Set $c_{jl}=|\cosh d_{jl}|$. Since

$$
 c_{jl}^2=\cosh^2 a_{jl}-\sin^2 b_{jl},\qquad
 |P(a,b)|=2\log\frac{\cosh a+|\sin b|}{|\cosh(a+i b)|},
$$

the same conclusion holds for $[-\log c_{jl}]_+$ near
zero, including diagonal matter factors. In particular

$$
 \sum_{\substack{1\le j\le N\\\mathrm{colours}}}
 |\log\cos(2y_j)|=o(NR)
\tag{5}
$$

by bounded truncation on $N$ terms followed by (4).

The same-node logarithm requires a separate estimate.
For $0<q<1/4$, subtract the two complex equations (3)
of [the finite system](universal.md) for $u_j,u_l$
within distance $q$, and take the real part. By (2) there,
the real part of each $\theta$ changes by at most $2\pi$.
If $c_{jp}>4q$, the derivative on the joining segment
is bounded by $C/c_{jp}$. Indeed the change in $\cosh d$
is bounded by $c_{jp}(\cosh q-1)+(1+c_{jp})\sinh q$,
less than a fixed fraction of $c_{jp}$. Hence

$$
 \#\{l\ne j:|u_j-u_l|\le q\}
 \le C\left[(k+h)q+
 \sum_{\substack{1\le p\le N\\\mathrm{second\ node}}}
          \min(1,q/c_{jp})\right].
\tag{6}
$$

Here the left side is bounded by twice the largest allowed
$|j-l|$, since the right sides of the lifted equations
are spaced by $2\pi$. Integrate (6) against $dq/q$ from
zero to $\delta<1/4$. Each summand on the right becomes

$$
 \begin{cases}
 \delta/c_{jp},&c_{jp}\ge\delta,\\
 1+\log(\delta/c_{jp}),&c_{jp}<\delta .
 \end{cases}
$$

After summing over $j$ and dividing by $NR$ this tends
to zero in upper limit as $\delta\downarrow0$. For
$c_{jp}<\sqrt\delta$ use (4), for the rest on bounded
separations use the bin bound, and outside $|a_{jp}|\le1$
use $1/c_{jp}\le1/|\sinh a_{jp}|$. Also $(k+h)/R\to0$.
The left side now controls the sum of
$[\log(\delta/|u_j-u_l|)]_+$. This proves convergence of
the truncated vector logarithm to the full one. The strip
excludes every other zero of $\sinh((u_j-u_l)/2)$.
At large separations the linear terms of the two
logarithms of (7) cancel pairwise and the remainder is
bounded by $C e^{-|a_{jl}|}$. This proves the integral
limit in (10) for the nondeterminant terms.

## The full determinant

The weights (6) of [the finite system](universal.md)
have modulus $2/c_{jl}$. Hadamard's inequality gives
an upper bound for $\log|\det D|$ by
$C N\log(2+N+k+h)$ plus the sum of the positive parts
of the row maxima of $-\log c_{jl}$ over the rows of both
nodes. After division by $NR$, truncate
at a fixed height and apply (4) to the excess. The upper
limit is at most zero. The same argument gives
$[\log\|D\|]_+=o(NR)$ for the spectral norm.

For $h>0$ the lower bound is $(h/2)^{2N}$ for the determinant
modulus, by the Hermitian part. For $h=0$ take the two unit
vectors constant on the nodes, with equal and opposite signs
respectively. The first maps to $-ik$ times the second.
By symmetry under transposition, expansion in the first row
and column gives

$$
 \det D=k^2\det D_E ,
$$

where $D_E$ is the compression to the orthogonal complement
of those two vectors. Its Hermitian part is positive definite,
so $|\det D_E|\ge\det(\operatorname{Re} L)_E$ by factoring
out the positive square root on both sides. Interlacing
bounds the latter below by the product of the nonzero
eigenvalues of $\operatorname{Re}L$ divided by its largest
eigenvalue.

By the matrix-tree theorem that product is $2N$ times the
sum of spanning-tree weights. Keep edges $(j,j)$ and
$(j,j+1)$ between the nodes, the former for all $j$ and the
latter for $j<N$. This is a path. Its weights obey

$$
 \operatorname{Re}w_{jl}
 \ge 2e^{-|t_j-t_l|}\cos(y_j+y_l)
 \ge 2e^{-|t_j-t_l|}
           \sqrt{\cos(2y_j)\cos(2y_l)} .
$$

The first inequality uses (4) of [the kernel](universal.md)
and the second uses concavity of $\log\cos$. The angle
loss is $o(NR)$ by (5), and the total length is
$t_N-t_1=o(NR)$ by convergence of the absolute first
moment and $S=R$. This gives the lower limit zero for
$\log\det D/(NR)$ also at physical ABJM levels.

[Return to the orbit and its contribution](universal.md)
