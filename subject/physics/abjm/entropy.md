# From ABJM partitions to the massive vacuum entropy

**[P+C]** For $U(N)_{k+h}\times U(N)_{-k}$ let $I_N$
count distinct regular Bethe vacua at generic fugacities,
modulo both Weyl groups. This is the genus-one Bethe sum.
At fixed positive integers $k,h$,

$$
 \boxed{\displaystyle
 \lim_{N\to\infty}\frac{\log I_N}{N^{2/3}}
   =\frac32\big(7h\zeta(3)\big)^{1/3}.}
 \tag{1}
$$

At $h=0$ and fixed $k>0$ the [ABJM count](vacua.md)
instead has

$$
 \lim_{N\to\infty}\frac{\log I_N}{\sqrt N}
 =\pi\sqrt{2k/3}.
 \tag{2}
$$

These are growth rates of the number of vacua. The
[magnetically twisted black-hole entropy](horizon.md)
weights vacua by handles and is a different observable.

## Crossover

Keep $h>0$ fixed. Write $L=N^{1/3}$ and allow a positive
integer sequence $k$ with $k/L\to\kappa\ge0$. Define
$t>0,\alpha\in\mathbb R$ by the rank fugacities
$X=\exp(\alpha-t/(2L))$, $Y=\exp(-\alpha-t/(2L))$.
The limiting log partition function in units $L^2$ is

$$
\begin{aligned}
 \Phi(t,\alpha)={}&\int_0^\infty
  \bigg[(\kappa+hx)\log(1+e^{\alpha-tx})\\
  &\quad +|\kappa-hx|\log(1+e^{-\alpha-tx})
  -2hx\log(1-e^{-tx})\bigg]\,dx .
\end{aligned}
\tag{3}
$$

The regular count has the limit

$$
 \boxed{\displaystyle
 \lim_{N\to\infty} L^{-2}\log I_N
 =\min_{t>0,\ \alpha\in\mathbb R}\big(t+\Phi(t,\alpha)\big).}
 \tag{4}
$$

For the upper bound, evaluate [the occupation product](mobile.md)
at $X,Y$ and divide by $X^NY^N=e^{-tL^2}$.
All coefficients are nonnegative. The two towers with
occupation zero or one, and the mobile tower with unrestricted
occupation, give the three Riemann sums in (3).
The origin singularity is integrable since $x\log x$
tends to zero. On every compact parameter rectangle with
$t>0$ the tails are bounded by an integrable polynomial
times a decreasing exponential. The same convergence
holds for the first two derivatives, using
$x/(e^{tx}-1)$ and $x^2e^{tx}/(e^{tx}-1)^2$ at the origin.

The objective is strictly convex. The two occupation
variances integrated against the squares of the linear
variations $-x\,dt\pm d\alpha$ already give a positive
definite form. Its sublevel sets are compact by the
$t$ term, the mobile contribution $2h\zeta(3)/t^2$,
and the two linear tails in $\alpha$ at finite $t$.
There is a unique minimum.

## A lower bound using only regular solutions

The issue is that the occupation product initially gives
an upper bound. We construct regular roots at exactly
$(N,N)$ with the same exponential rate.

Fix $0<a<b$ and $0<\rho<1$. Use only labels $aL\le j\le bL$
in the two odd towers, and $aL\le\ell\le bL$ in the
mobile tower. For an interval of $\ell$ pairs and direction
$\sigma=\pm1$ let $C$ be its mean first-node site.
The centre equation of [the bound](mobile.md) says that

$$
 \zeta=B p^{hC-\sigma k},\qquad \zeta^\ell=1 .
$$

On any one orbit all the intervals have the same $\zeta$:
the quotient would be a root of unity equal to an integer
power of $p$. Keep only choices for which the order
of $\zeta$ is at least $L^{4/5}$. For each integer $d$,
there are at most $2hd$ choices at a given length whose
phase has order $d$, and only multiples of $d$ occur.
The number removed is at most

$$
 2h\sum_{\substack{1\le d<L^{4/5}\\\mathrm{phase\ orders}}}
 d\lfloor bL/d\rfloor=O(L^{9/5}).
$$

This costs $o(L^2)$ in the logarithm and its first two
derivatives for the fixed window. Each surviving orbit
contains at most $2bL^{1/5}$ different intervals since
each length and direction occurs at most once.

Let $\Phi_{a,b}$ be (3) integrated over $[a,b]$.
Use the minimizer of $\rho t+\Phi_{a,b}(t,\alpha)$,
again unique by strict convexity and compact sublevels.
Assign each occupation its normalized product probability
using $X,Y$ at those values. The allowed binary modes are
independent Bernoulli variables, and the mobile modes
independent geometric variables. For total ranks $r,n$
put $E=(r+n)/2$, $D=r-n$. Differentiating the log
partition function gives

$$
\begin{aligned}
 \mathbb E(E)/L^3&\longrightarrow
 -\partial_t\Phi_{a,b}=\rho,&
 \mathbb E(D)/L^2&\longrightarrow
 \partial_\alpha\Phi_{a,b}=0,\\
 \operatorname{Var}(E)&=O(L^4),&
 \operatorname{Var}(D)&=O(L^2).
\end{aligned}
$$

By Chebyshev, a set of probability tending to one has
$E=\rho L^3+o(L^3)$, $D=o(L^2)$ uniformly, taking for
example deviations from the actual means of at most
$L^{5/2}$ and $L^{3/2}$. Its cardinality has logarithm

$$
 L^2\big(\rho t+\Phi_{a,b}(t,\alpha)+o(1)\big),
$$

since each unnormalized weight is
$\exp(\alpha D-tE/L)$. We now inject all these
occupations into the regular solutions.

1. Reserve $m=\lceil 2bL^{1/5}\rceil+2$ extra odd intervals.
   By the prime number theorem choose $m$ distinct primes
   $P_i$ between $L^{3/2}$ and $2L^{3/2}$. For each, solve
   $c_iP_i=k\bmod h$ with $1\le c_i\le h$, and put
   $s_i=(c_iP_i-k)/h$. For large $L$ these are positive,
   distinct, and larger than twice the window cutoff
   plus two. No prime divides another chosen level, any
   original nonzero level or $h$, and all exceed $2m^3$.
   Their total cost in $E$ is $O(L^{17/10})$ and in
   $D$ it is $m$. Choose one centre of each new type.
2. Balance the remaining $o(L^2)$ difference with odd
   intervals of the required sign at $j<aL$. This costs
   $o(L^3)$. Indeed the available counts at $0\le j<w$
   on the two sides are at least $h(w^2-1)/4$ each.
   The smaller tower obeys this by minimizing
   $\sum_{\substack{0\le j<w\\\mathrm{odd\ levels}}}|k-jh|$ at a median. Thus $w=o(L)$ suffices.
3. At equal ranks the remaining deficit is
   $(1-\rho)L^3+o(L^3)$, an integer. Fill it with that
   number of copies of one length-one mobile interval.
   Its phase has order one, hence its orbit is separate.
   A single stack can have arbitrary occupation.

The auxiliary levels of step 1 still satisfy the
[spectator criterion](spectator.md) after steps 2 and 3.
Consequently every resulting solution is regular. The
original window can be read off from the final occupation,
so the construction is injective.

Finally send $a$ down to zero and $b$ to infinity,
then $\rho$ up to one. The minimizers stay in a fixed
compact set for $\rho\ge1/2$ and sufficiently wide windows,
using any one fixed inner window for a lower bound.
The uniform convergence above gives the lower half of (4).

## Closed saddle equations

For $j=2,3$ write $F_j(u)=-\operatorname{Li}_j(-e^u)$
on the real branch. Then $F_3'=F_2$ and
$F_2'(u)=\log(1+e^u)$. Integrating and fixing constants
at zero gives

$$
 F_2(u)+F_2(-u)=\frac{\pi^2}{6}+\frac{u^2}{2},\qquad
 F_3(u)-F_3(-u)=\frac{\pi^2u+u^3}{6}.
$$

Set $\gamma=t\kappa/h$ and $\mu=\alpha+\gamma$.
Splitting the absolute value at $x=\kappa/h$ gives

$$
\begin{aligned}
 \frac{t^2}{h}\Phi
 ={}&\gamma(F_2(\alpha)+F_2(-\alpha))
 +F_3(\alpha)-F_3(-\alpha)+2F_3(-\mu)+2\zeta(3)\\
 ={}&F_3(\mu)+F_3(-\mu)+2\zeta(3)
 -\frac{\gamma^2\mu}{2}+\frac{\gamma^3}{3}.
\end{aligned}
$$

In the independent variables $t,\mu$ the two stationary
equations are

$$
 \boxed{\begin{aligned}
   \gamma^2&=2\big(F_2(\mu)-F_2(-\mu)\big),\\
   t^3\left(1+\frac{\kappa^3}{3h^2}\right)
    &=2h\big(F_3(\mu)+F_3(-\mu)+2\zeta(3)\big).
 \end{aligned}}
$$

The value in (4) is

$$
 \frac32 t\left(1+\frac{\kappa^3}{3h^2}\right)
 -\frac{\kappa^2}{2h}\mu .
$$

At $\kappa=0$, $\mu=0$ and $F_3(0)=3\zeta(3)/4$,
so $t^3=7h\zeta(3)$, proving (1). At this point
$4/7$ of the rank in the limiting gas is carried by
mobile pairs since their energy derivative is $4h\zeta(3)/t^3$.
The other $3/7$ comes from the two rectangular towers.

## Opposite levels

For $h=0$ use (4) of [the ABJ count](vacua.md) at $d=0$.
The zero lattice vector gives a lower bound by the
$k$-coloured partition coefficient. Even taking $k$
ordinary partition numbers at ranks differing by at most
one and summing to $N$ gives the lower rate in (2) by
the Hardy–Ramanujan formula. For the upper bound evaluate
at $t=e^{-\beta}$, $\beta=\pi\sqrt{k/(6N)}$. The lattice
theta series is at most the $k$th power of
$1+\sqrt{2\pi/\beta}$ by the Gaussian integral. The
partition logarithm is at most $k\pi^2/(6\beta)$ by
the decreasing integral test. This gives (2).

The crossover is consistent with it. Dividing the minimum
in (4) by $\sqrt{\kappa}$ and sending $\kappa$ to infinity
gives $\pi\sqrt{2/3}$. For the upper bound use
$t=\pi\sqrt{\kappa/6}$, $\alpha=0$ in (3). The correction
to $\kappa\pi^2/(6t)$ is bounded by a constant times
$h/t^2$. For the lower bound restrict the first two
integrals to $0\le x\le\sqrt{\kappa}$. Their sum is at
least

$$
 2(\kappa-h\sqrt{\kappa})
 \int_0^{\sqrt{\kappa}}\log(1+e^{-tx})\,dx
$$

for large $\kappa$ by convexity in $\alpha$. The upper
bound then forces $t/\sqrt{\kappa}$ to be bounded above
and away from zero at the minimum, using the subinterval
through $\min(1/t,\sqrt{\kappa})$. Extending the integral
to infinity has exponentially small cost in this range.
Minimizing $t+\kappa\pi^2/(6t)$ gives the stated limit.

## The typical fraction and its unique maximum

For a uniformly chosen regular vacuum let $M$ be the number
of pairs in its mobile intervals, including repetitions.
For any fixed $\varepsilon>0$ and the minimizing $t$ in (4),
there is $c>0$ such that for sufficiently large $N$,

$$
 \Pr\left(\left|\frac{M}{N}-\frac{4h\zeta(3)}{t^3}\right|
                 \ge\varepsilon\right)\le e^{-cN^{2/3}} .
$$

Indeed insert $\exp(\lambda M/L)$ in the product upper
bound at the same $t,\alpha$, with $|\lambda|<t$.
Subtracting (4) gives

$$
 \limsup_{N\to\infty} L^{-2}
 \log\mathbb E\exp(\lambda M/L)
 \le 2h\zeta(3)\big((t-\lambda)^{-2}-t^{-2}\big).
$$

The right derivative and left derivative at zero coincide.
Apply the exponential Markov inequality on either side.
The same argument gives a limiting density in the scaled
mobile length $x=\ell/L$ by tilting on any fixed subinterval
of $x>0$. Its rank integral is

$$
 \int_0^\infty\frac{2hx^2}{e^{tx}-1}\,dx
 =\frac{4h\zeta(3)}{t^3}.
$$

To locate the maximum parameterize by $\mu\ge0$.
Set $D(\mu)=F_2(\mu)-F_2(-\mu)$ and
$B(\mu)=2(F_3(\mu)+F_3(-\mu)+2\zeta(3))-\gamma^3/3$,
where $\gamma=\sqrt{2D(\mu)}$. Then

$$
 \frac{t^3}{h}=B,\qquad
 \frac{\kappa}{h^{2/3}}=\frac{\gamma}{B^{1/3}},
 \qquad\frac{4h\zeta(3)}{t^3}=\frac{4\zeta(3)}{B}.
$$

This parametrization is increasing in $\kappa$. Indeed
$\gamma^2\le\mu^2+\pi^2/3$ and

$$
 B\ge4\zeta(3)+\frac{\mu^3+\pi^2\mu-(\mu^2+\pi^2/3)^{3/2}}{3}
 \ge4\zeta(3)-\frac{\pi^3}{9\sqrt3}>0
$$

by differentiation of the middle expression. Every
$\mu$ gives a stationary point, unique at its $\kappa$
by strict convexity. Thus the continuous parameter map
is injective, starts at zero and covers all $\kappa\ge0$.

Now

$$
 D'=2\log(2\cosh(\mu/2)),\qquad
 B'=\gamma(\gamma-D'),\qquad
 (\gamma^2-(D')^2)'=2D'(1-\tanh(\mu/2))>0.
$$

The last difference goes from $-4\log^2 2$ to $\pi^2/3$.
Therefore the mobile fraction increases, has a **single
maximum**, then decreases to zero. Bisection of the
displayed monotone equation gives the rigorous enclosures

$$
\begin{aligned}
 0.77400263924767184813
 &<\frac{\kappa_{\rm max}}{h^{2/3}}<0.77400263924767184814,\\
 0.58971554250485064571
 &<\frac{4\zeta(3)}{B_{\rm min}}<0.58971554250485064572.
\end{aligned}
$$

Run `python subject/physics/abjm/entropy.py` with
python-flint and SymPy. The independent interval integrals
use $w=tx$ and split at $\gamma$. They replace
$-2w\log(1-e^{-w})$ under the integral by $w^2/(e^w-1)$
by parts. On $0<w<2^{-56}$ this last integrand is bounded
by $w$. Above $128$ the omitted tail for each integrand
is bounded using $2w^2 e^{24-w}$, with the input bounds
$|\alpha|,\gamma<24$ checked in each case. The
[replay](entropy.log) encloses the two saddle constraints
and the value from the original integrals.
