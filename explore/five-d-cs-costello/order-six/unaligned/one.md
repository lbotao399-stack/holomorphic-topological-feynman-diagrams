# A four-edge ring with one integral power

The [4,153 mixed leaves](one.jsonl) of the [prism reduction](ibp.py)
have position values in
$$
 \sqrt\pi\big(\mathbb Q+\mathbb Q\pi^2+\mathbb Q\zeta(3)
       +\mathbb Q\pi^2\log 2+\mathbb Q K\big),
 \qquad K=4\beta(4)+\frac{\pi^2}{6}\beta(2),
 \qquad \beta(k)=\sum_{j\ge0}\frac{(-1)^j}{(2j+1)^k}.
$$
Each line records the doubled indices and the five coefficients in
this order, with $\sqrt\pi$ removed. The evaluation is exact. No
independence of these numbers is assumed. The [code](one.py)
works through a single angular integral, followed by rational
arithmetic in a short list of iterated integrals.

## Reflection and normalization

Use the edge order $12,1A,1B,2A,2B,AB,1X,2X,AX,BX,1Y,2Y,AY,BY,XY$.
Set $q=13/2$. Fix $Y$ at infinity, $2$ at zero and one of the other
vertices on the unit sphere. Use measure $d^{13}v/\pi^q$ at each
of the three free vertices. The power $\alpha$ means a factor
$|v-w|^{-2\alpha}$. The missing edges are $AB,1X$. Write
$(d,a,f,c,b)$ for the first five **doubled** powers and
$(x,y,z,m)$ for those from $X$ to $2,A,B,Y$. The latter are positive
even integers less than 13 and sum to 26.

Reflect the star at $X$ in the pairs $(2,A)$ and $(B,Y)$.
Its four **ordinary** powers $u=(x,y,z,m)/2$ become
$(q-u_A,q-u_2,q-u_Y,q-u_B)$. Add
$\Delta=u_2+u_A-q$ to the direct $2A$ power, subtract it from $BY$,
and multiply the reflected integral by
$$
 \prod_{i=2,A,B,Y}\frac{\Gamma(q-u_i)}{\Gamma(u_i)}.
$$

Here is a justification of the reflection with its prefactor.
Include the four original gamma factors on the star. The Mellin
representation uses six variables $d_{ij}=d_{ji}$ on its anchor pairs,
with row sums $u_i$. The integrand is the product of
$\Gamma(d_{ij})$ and the corresponding distance powers, omitting
distances to $Y$. All contours have positive real parts. Indeed,
in the [three-point parametrization](../six-core/mixed.md#mixed-stars)
split the factor
$\Gamma(u_Y)(\sum 1/s_i)^{-u_Y}$ by Mellin inversion, using
$\prod \Gamma(v_i)s_i^{v_i}$ with $\sum v_i=u_Y$ and the usual
two vertical measures $dv_i/(2\pi\mathrm i)$. The three remaining
gamma integrals assign $d_{iY}=v_i$ and
$d_{jk}=q-u_Y-u_i+v_i$ for the complementary pair. The lower bounds
$\max(0,u_i+u_Y-q)$ sum to less than $u_Y$ by $0<u_i<q$ and
$\sum u_i=2q$. Thus these integrals converge on the indicated
contours. Now $d_{2A}-d_{BY}=\Delta$. Exchanging just these two
variables preserves the gamma factors and the absolute contour
Jacobian. It gives exactly the new margins and direct powers above.

Take the four vertices $1,A,X,B$ in cyclic order starting at zero.
The rim powers $\beta_i$ on the edge from $i$ to $i+1$ and powers
$\gamma_i$ to the hub $2$ now satisfy
$$
 2\beta=(a,13-x,13-m,f),\qquad
 2\gamma=(d,c+x+y-13,13-y,b).
$$
Only $\beta_3$ is integral. A direct power to the hub may be negative.
The reflection is a pointwise equality of star values with their
direct distance factors, so it preserves integrability.

## Separating the radial transform

For $v_i=e^{r_i}\omega_i$ with $\omega_i$ on the unit sphere use
probability measure on directions, including the fixed vertex by
rotation invariance. Put
$$
 A_i=2q-2\gamma_i-\beta_{i-1}-\beta_i,\qquad
 c_i=\sum_{j=0}^i A_j,\qquad D_i=q-1-\beta_i,\qquad h=13-f.
$$
The radial weight is $\exp(\sum_i c_i(r_i-r_{i+1}))$ with $c_3=0$.
The three free radii contribute $8/\Gamma(q)^3$. At spherical
harmonic degree $n$, put $s=n+q-1$. The eigenvalue $k_i(v)$ of
$(2\cosh v-2\omega\cdot\omega')^{-\beta_i}$ has transform
$$
 \int_{\mathbb R}e^{w v} k_i(v)\,dv
 =
 \frac{\Gamma(q)\Gamma(q-\beta_i)}{2\Gamma(\beta_i)}
 \prod_{\pm}
 \frac{\Gamma((s-D_i\pm w)/2)}{\Gamma((s+D_i+2\pm w)/2)}
 \quad (|\operatorname{Re} w|<s-D_i).
$$
For example integrate a homogeneous harmonic polynomial of degree
$n$ against
$|v|^{-2a'}|v-e|^{-2\beta_i}d^{13}v/\pi^q$ for a unit vector $e$
and $a'=q+(n-w-\beta_i)/2$. The Gaussian average of the polynomial
equals its value at the mean, hence supplies the $n$th power of
the second Schwinger share. The scale integral gives
$\Gamma(a'+\beta_i-q)$ and the share integral gives
$\mathrm B(q-\beta_i,q-a'+n)$. Dividing by the two original gamma
factors and by the radial coefficient $2/\Gamma(q)$ gives the
transform. For larger $n$ first use $|\operatorname{Re} w|<\beta_i$
and then the extra order $n$ of angular orthogonality at large
$|v|$. Equivalently the Gaussian proof can be continued in $w$
within the displayed strip.

At distinct radii the spherical kernels are smooth. Their eigenvalues
are nonnegative since the exponential representation integrates
positive multiples of the kernels $\exp(t\omega\cdot\omega')$ for
$t>0$, which have nonnegative power series coefficients. The closed
angular contraction is the sum of the products of the four eigenvalues
times the harmonic multiplicity. Thus summation and radial integration
commute. The radial differences sum to zero and have unit Jacobian
on omitting one difference. Impose that constraint by a single
bilateral transform variable $w$, so the four transform arguments
are $w+c_i$.

Set $z=(s-w)/2$. Define two lists with multiplicities
$$
 P_\pm=\{\beta_3-\beta_i\pm c_i-2j:
           i=0,1,2,\quad 0\le j\le D_i\}.
$$
The common strip is nonempty already at $n=0$. On every row
the code checks
$$
 13-h>\max(0,\max P_+)+\max(0,\max P_-).
$$
Indeed the two lower bounds on the real parts of $z,s-z$ are
$(D_3+\max(0,\max P_\pm))/2$. One may therefore tilt the four
kernels by a common real exponential to use ordinary Fourier
inversion. The transformed product is absolutely integrable by
the three finite rational factors and the gamma-ratio decay of
the fourth. Each tilted kernel is integrable and any of the first
three is bounded and continuous, so the convolution can be evaluated
at zero.

Writing
$$
 F_P(z)=
 \frac{\Gamma(z-D_3/2)}{\Gamma(z+D_3/2+1)}
 \prod_{r\in P}(z-(D_3+r)/2)^{-1},
$$
the remaining contour at degree $n$ consists of
$F_{P_+}(z)F_{P_-}(s-z)\,dz/(2\pi\mathrm i)$.
The Jacobian two and the four factors $1/2$ from the transforms
cancel the free radial eight. There will be two further factors
$1/\Gamma(h/2)$ from the beta kernels below. Including the reflection,
the full external multiplier is therefore
$$
 \frac{\Gamma(q)}{\Gamma(h/2)^2}
 \prod_{\alpha\in(u_2,u_A,u_B,u_Y,\beta_0,\ldots,\beta_3)}
       \frac{\Gamma(q-\alpha)}{\Gamma(\alpha)}
 \ \in\ \sqrt\pi\,\mathbb Q .
$$

## Inverse Mellin integral

Take ordinary partial fractions of the rational product in each
$F_P$. All $r$ are integers of multiplicity at most two. For a pole
of order $i$ at $(D_3+r)/2$ the inverse Mellin function, with
$1/\Gamma(h/2)$ taken out, is
$$
 t^{-(D_3+r)/2}
 \int_t^1 v^{r/2-1}(1-v)^{h/2-1}
        \frac{\log^{i-1}(v/t)}{(i-1)!}\,dv,\qquad 0<t<1.
$$
This is the multiplicative convolution of the inverse power of
the simple linear denominator with the beta kernel for the gamma
ratio. The contour integral above is the Mellin integral of the
product of the two inverse functions. The common strip justifies
this product formula. Before partial fractions the factors are
positive convolutions. At $t=1$ each inverse has order
$h/2-1+|P|$, while the strict common strip controls $t=0$.

The dimension generating function for degree-$n$ harmonics is
$(1-t^2)/(1-t)^{13}$ by subtracting the traces from the symmetric
tensors. Thus all degrees sum at once. Put $t=\cos^2\theta$ and write
$$
 H_{r,1}(\theta)=2\int_0^\theta\sin^{h-1}v\cos^{r-1}v\,dv,
 \qquad
 H_{r,2}(\theta)=2\int_0^\theta\tan v\,H_{r,1}(v)\,dv.
$$
With partial fraction coefficients understood, the term for
$(r,i)$ and $(u,j)$ is
$$
 2\int_0^{\pi/2}
 (1+\cos^2\theta)\cos^{12-h-r-u}\theta\,
 \sin^{-23}\theta\,H_{r,i}(\theta)H_{u,j}(\theta)\,d\theta .
$$
Keep common cutoffs when expanding the integrand. The original
grouped expression converges, and individual powers at zero can
diverge. Linearity of the constant term in $\sin\theta$ at zero
and $\cos\theta$ at the upper endpoint therefore gives the ordinary
integral after adding all terms.

## Finite trigonometric arithmetic

In the rest of this note write $J(w)$ for the ordered integral of
a word $w$ on $[0,\pi/2]$, **outermost letter first**. The letters
$x,s,c,t,l$ respectively denote $d\theta$ multiplied by
$1,\csc\theta,\sec\theta,\tan\theta,\cot\theta$. Use constant
terms at singular endpoints. The partial fractions give 2,699
distinct pairs before including their rational coefficients.

The routine 'trig' uses the product rule
$$
 d(\sin^a\theta\cos^b\theta)
 =(a\sin^{a-1}\theta\cos^{b+1}\theta-
 b\sin^{a+1}\theta\cos^{b-1}\theta)\,d\theta
$$
and $\sin^2+\cos^2=1$ to move each exponent toward $-1,0,1$.
At the last step $\csc\theta\sec\theta=\cot\theta+\tan\theta$.
This yields a rational primitive plus simple letters. Apply it
first to each $H$ and shuffle the resulting products of words.
Integrate the outer rational factors by parts. Differentiating
a word removes its first letter, so this terminates. For a primitive
$\sin^a\theta\cos^b\theta$ times a word, the lower constant is the
Taylor coefficient of degree $-a$ of the word times
$(1-\sin^2\theta)^{b/2}$ in the variable $\sin\theta$. All inner
words are smooth at zero. The upper constant is zero for $b>0$
and the word value for $b=0$. The code verifies $b\ge0$ on every
outer primitive. The antiderivatives of individual simple letters
use their usual logarithmic constant terms.

The replay checks that every answer is a rational combination of
$1$ and precisely the following four word expressions, allowing
zero coefficients.
$$
 \begin{aligned}
 J(xx)&=\pi^2/8,\\
 J(tc)-J(cc)&=-\pi^2/24,\\
 J(lcc)-J(lxx)+J(xtx)/2&=21\zeta(3)/16-\pi^2\log(2)/8,\\
 J(sxtc)+J(sctx)+2J(stcx)+2J(stxc)&=K.
 \end{aligned}
$$
For the second line substitute $v=\log(\sec\theta+\tan\theta)$.
The integral is $-2\int_0^\infty v/(1+e^{2v})\,dv$. The same
substitution gives $J(lcc)=\int_0^\infty v^2/\sinh(2v)\,dv
=7\zeta(3)/16$ by geometric summation.
Integration by parts gives $J(lxx)=-\int\theta\log\sin\theta\,d\theta$
and $J(xtx)=\int(\pi/2-2\theta)\log\cos\theta\,d\theta$ over the
quarter circle. The Fourier series for $\log(2\sin\theta)$,
obtained from the real part of $\log(1-r e^{2\mathrm i\theta})$
as $r$ increases to one, gives
$J(lxx)=\pi^2\log(2)/8-7\zeta(3)/16$ and $J(xtx)=7\zeta(3)/8$.
The endpoint logarithms have integrable majorants in this limit.

## Exact evaluation of the last angular constant

The independent numerical review suggested the beta expression for
$K$. The following proof uses only products and rational matrix ranks.
Under $y=\tan(\theta/2)$ the endpoints are zero and one. Denote
$dy/y$ by $Z$ and $\mathrm i^a\,dy/(1-\mathrm i^a y)$ by $B_a$
for $a=0,1,2,3$. Then
$$
 s=Z,\quad x=-\mathrm i(B_1-B_3),\quad c=B_0-B_2,\quad
 t=B_0+B_2-B_1-B_3 .
$$
A convergent word is one not starting with $B_0$ or ending with $Z$.
The word $Z^{k_1-1}B_{a_1}\cdots Z^{k_d-1}B_{a_d}$ has value
$$
 \sum_{n_1>\cdots>n_d\ge1}
 \prod_{j=1}^d\frac{\mathrm i^{(a_j-a_{j-1})n_j}}{n_j^{k_j}},
 \qquad a_0=0.
$$
Expand the geometric series up to an endpoint $\rho<1$ first.
The resulting factor $\rho^{n_1}$ can be removed by Abel's theorem.
For $k_1=1$ summation by parts in the nontrivial phase proves
convergence, since the inner cutoff sum is bounded by a power of
$\log(2n_1)$ and its successive differences by such a power divided
by $n_1$. Thus all convergent words have cutoff errors bounded by
a power of the logarithm divided by the cutoff.

Multiply two convergent words of total length four in two ways.
Shuffling their integration variables gives the first expansion.
Merging the two strict index lists gives the second. Tied indices
add the two exponents and add the two colour differences modulo four.
In [the rank certificate](one_beta.py) the letters are encoded by
'z' and the four digits. The first family gives 376 equations.

For 80 more equations multiply a convergent word $w$ of length
three by $B_0$. In each expansion the only divergent term is the
prepended word $B_0 w$. If $Z_N(w)$ is the series with outer
index at most $N$ and $Z_\infty(w)$ its value, subtraction of the
leading divergence leaves exactly
$$
 \sum_{n=1}^\infty \frac{Z_{n-1}(w)-Z_\infty(w)}{n}
$$
for that word in both expansions. In the series subtract the
harmonic sum times $Z_\infty(w)$, and for the integral subtract
$-\log(1-\rho)Z_\infty(w)$. The displayed series converges absolutely
by the cutoff estimate, and its Abel limit gives the latter constant.
The error of replacing the other factor by its limiting value
in either product tends to zero even after multiplication by the
logarithm. This follows for the Abel limit by averaging the cutoff
errors with weights $(1-\rho)\rho^N$. Hence the two divergent
words cancel exactly.

Take imaginary parts using the 182 conjugate pairs of nonreal-letter
words. The integer matrix of 456 relations has rational rank 162.
Adjoining the expansion of
$$
 3K-6J(sssx)-2J(xx)J(sx)
$$
after division by $-\mathrm i$ and applying the same imaginary-part
rule leaves rank 162. Indeed each term of the expansion before the
division contains one or three occurrences of $x$, and the original
expression is real. This proves that the expression vanishes.
Since $J(s^{j-1}x)=2\beta(j)$ by geometric summation, the stated
evaluation of $K$ follows.

## Rational enclosure and replay

For an independent bound [one_bounds.py](one_bounds.py) splits the
four words defining $K$ at $\pi/4$. Reverse the order of the prefix
above the split and reflect $\theta\mapsto\pi/2-\theta$, exchanging
$s,c$ and $t,l$. This yields products of integrals on the lower
interval. In $y$ the endpoint is $\sqrt2-1$. The five kernels
multiplied by $y$ are
$$
 2y/(1+y^2),\quad 1,\quad 2y/(1-y^2),\quad
 4y^2/(1-y^4),\quad (1-y^2)/(1+y^2)
$$
in order $x,s,c,t,l$. At radius $1/2$ their absolute power-series
norms are at most two. Integration divides every positive-degree
coefficient by its degree. No innermost letter in these products
has a pole at zero. Thus a word of length $j$ has absolute series
norm at most $2^j$ and truncation error at most $2^j(83/100)^n$
through degree $n$. Rounding its argument down at scale $M$ costs
at most $12\cdot 2^j/M$ by the derivative bound on $[0,83/200]$.
Rounding coefficients and each Horner step costs at most $4/M$
in total. Across the thirty products counted with multiplicities,
these bounds give error less than
$2^{14}((83/100)^n+1/M)$ for the parameters used. In particular
$$
 \lfloor 10^{38} K\rfloor=546248121688740637532025558109558268124.
$$

Run from this folder. The first and third scripts need only Python.
The rank certificate also uses python-flint.

~~~sh
python -B one.py | cmp - one.jsonl
python -B one_beta.py
python -B one_bounds.py
~~~
