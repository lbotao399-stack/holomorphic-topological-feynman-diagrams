# Finite multiple-polylogarithm reduction of arbitrarily many direct exchanges

Take $n\ge1$ direct exchanges on the [two straight Wilson lines](../../../../line-defects/4d-cs-crossing/README.md), both orders prescribed and all holomorphic endpoint derivatives chosen independently. Keep $0<\theta<\pi$ and $z=z_A-z_B\ne0$. Put $q=e^{i\theta}$, $s=\sin\theta$, $c=\cos\theta$. With counts $a_j,b_j$ at the two ends of edge $j$ and $m_j=1+a_j+b_j$, remove the prefactor
$$
 \hbar^n z^{-n-\sum_j(m_j-1)}(-1)^{\sum_j a_j}
                  \prod_j(m_j-1)!
$$
and the colour and couplings. Denote the remaining ordered probability by $\mathcal P$.

Use the following iterated integrals, also called hyperlogarithms, with the letters listed in increasing order of integration variables:
$$
 I_b(a_1,\ldots,a_k)
   =\int_{0<t_1<\cdots<t_k<b}
     \prod_{j=1}^k\frac{dt_j}{t_j-a_j}.
$$
The empty word is one. Weight means the number $k$ of integration variables. In the final list use **convergent** words, so the first letter is nonzero and the last differs from the finite endpoint $b=1$.

**Theorem.** Every $\pi^n\mathcal P$ is a finite $\mathbb Q(i,q)$-linear combination of $I_1$ of weights at most $2n$ with letters in
$$
          \{0\}\ \cup\ \{i^a q^h:0\le a<4,\quad |h|\le 2^n\}.
 \tag{1}
$$
The same holds at every order of angular differentiation, including derivatives in $c$ at fixed $c\in(-1,1)$. In particular at any rational multiple of $\pi$ these are cyclotomic multiple polylogarithm values, with level dividing the least common multiple of four and the order of $q$. At a right angle every Taylor coefficient, odd or even, uses only level four. The construction is pointwise at any fixed angle. Coincident letters are treated as equal from the start.

This is a finite reduction of the original ordered integrals to a specified list independent of derivative orders. It does not require solving a differential equation numerically or continuing a series to the angle of interest. Smaller spaces occur, as in the [elementary three-exchange formulas](../cubic/README.md), [four exchanges at right angles](../perpendicular/README.md), and [even Taylor coefficients](../even/README.md). Bulk interaction vertices are outside this theorem.

## 1. A change of variables that controls collisions

Each normalized density on the signed line parameters $X,Y$, divided by the spectral modulus, is
$$
 \frac{m s}{\pi(1+X^2+Y^2-2cXY)^{m+1}}\,dX\,dY .
 \tag{2}
$$
This follows from the [single-edge normalization](../cubic/README.md#1-overlap-of-two-labelled-order-intervals), including the sign of the B derivatives. At an interior angle the denominator bounds a positive constant times $1+X^2+Y^2$. Arbitrarily many angular derivatives of the density are dominated on a compact neighbourhood by a constant times that same integrable density, since $2|XY|\le X^2+Y^2$. Thus differentiation under every original integral is valid, and contributes only rational factors in the coordinates and $i,q$ with the same denominator factors. It suffices to work with these rational numerators from the outset.

Split both orders by signs and then order all absolute values on each line. With a prescribed signed order, each word of signs in order of increasing magnitude assigns labels uniquely. The negative labels occupy the initial block in reversed magnitude order and the positive labels the last block. Thus there are $4^n$ such cells for a fixed pair of orders. Ties do not contribute.

In a cell write
$$
 X=\sigma\,\frac{Z^{-1}-Z}{2s},\qquad
 Y=\tau\,\frac{t}{2s},
 \qquad 0<Z<1,\quad 0<t<\infty,\qquad \xi=\sigma\tau,\quad
 \sigma,\tau\in\{-1,1\}.
$$
Reverse the absolute order for the $Z$ variables, so they too are integrated in increasing order. On removing $1/\pi$, the positive density is
$$
  \frac{m s(4s^2)^m(1+Z^{-2})}
       {(t-\lambda_+)^{m+1}(t-\lambda_-)^{m+1}}\,dZ\,dt,\qquad
  \lambda_\pm=\xi(q^{\pm1}/Z-q^{\mp1}Z).
 \tag{3}
$$
Both poles are nonreal. Here and below the $Z$'s are real integration variables, distinct from the spectral separation $z$.

Write $L(A)=A-A^{-1}$. Then each pole is $L(\xi q^{\pm1}/Z)$. The exact factorization
$$
                L(A)-L(B)=(A-B)(1+1/(AB))
 \tag{4}
$$
is the reason no general algebraic letters arise. Zeroes of a pole, differences of two poles, and poles of these rational functions give only coordinate zeros, fixed values $i^a q^h$ with $|h|\le1$, and
$$
           Z_i=\kappa Z_j^{\epsilon},
 \qquad \epsilon=\pm1,\qquad
           \kappa=\pm q^{2d},\quad |d|\le1 .
 \tag{5}
$$
For instance the conjugate pair at a single coordinate has difference proportional to $Z+Z^{-1}$. No two poles at distinct ordered coordinates can coincide in the open cell, by their distinct magnitudes in (4) before applying $L$.

## 2. Rules for the finite integration

The following conventions describe the precise algorithm, including the limits of moving letters. They use just ordinary partial fractions, ordered integration and real positive paths.

### Regularized endpoints and primitives

For intermediate words allow endpoints $0,b$ as letters and $b=\infty$. At a finite endpoint take the coefficient of $\epsilon^0(\log\epsilon)^0$ for an absolute cutoff of distance $\epsilon$, and at infinity use the cutoff $1/\epsilon$. Use independent lower and upper cutoffs. By integrating one letter at a time, the expansions are in nonnegative powers and logarithms of the cutoff. In fact a last letter at the endpoint supplies the differential of a logarithm, and every other last letter has a regular Taylor expansion there. At the lower endpoint use the first letter, and at infinity invert the integration variable. Splitting a path at an interior point separates the two expansions. A rational factor can introduce finitely many negative powers, so compute the expansions through its pole order **before** taking a constant term. The positive-degree coefficients at the endpoint are obtained by the same integration of power-log series, with initial constants the regularized endpoint words. Only differences of letters and distances to endpoints occur in denominators.

Products of words at the same endpoint expand by shuffling their ordered variables. Taking the indicated regularized constants preserves this identity for words since their expansions have no negative powers. On $(0,1)$ the regularized one-letter words $I_1(0)$ and $I_1(1)$ both vanish. Shuffling them with shorter words successively removes leading zeros and trailing ones. This leaves convergent words and rational coefficients.

For a rational function times $I_t(w)$ integrate in $t$ by partial fractions. A simple pole appends its letter on the right of $w$. For a polynomial or a higher pole choose a rational primitive and integrate by parts. The remaining integration differentiates the word, removing its last letter and introducing its simple pole. This terminates by decreasing word length. Endpoint values use the preceding expansion rule. There is at most one extra letter in each integration. All steps agree with the usual integral when the combined integrand converges. Use one common cutoff within an integration before adding terms. This precaution applies after taking partial fractions even when the original graph is positive.

### Differentiating a word in a parameter

Set $a_0=0$, $a_{k+1}=b$. For variations of letters and endpoint along a region without new collisions,
$$
 d I_b(a_1,\ldots,a_k)=
 \sum_{j=1}^k I_b(a_1,\ldots,\widehat a_j,\ldots,a_k)
 \left[d\log(a_{j+1}-a_j)-d\log(a_{j-1}-a_j)\right].
 \tag{6}
$$
Here $d\log F$ means $dF/F$. A difference identically zero contributes zero in its own term. A difference with infinity also contributes zero. To verify (6), first truncate the endpoints. The letter variation is
$-da_j\,\partial_{t_j}(t_j-a_j)^{-1}$. Integrating that derivative on its interval leaves terms at the two neighbours. On a common boundary the two derivatives combine by the difference of the letter velocities, and partial fractions give the two adjacent terms of (6). For equal letters the velocity difference is zero before partial fractions. The moving upper limit contributes its own velocity in exactly the same way. With absolute cutoffs the difference of an endpoint letter from its truncated endpoint is constant, so its logarithmic differential vanishes. Terms with the upper cutoff at infinity tend to zero against any power of its logarithm. Taking constant terms proves (6), as all expansions at fixed collision pattern have locally analytic parameter coefficients. This last property also follows by using a fixed interior split and Taylor expansion at the two ends.

Consequently if the logarithmic derivatives in (6) have only known simple poles in a variable $Z$, expand the word in hyperlogarithms of $Z$ by induction on its length. Expand the shorter words first, then append the simple-pole letters. The integration constant needed is the regularized value at $Z=0$. The appended words there have zero regularized constant unless empty. This operation preserves the bound on the sum of the word lengths, including any word lengths in the constants. The two kinds of regularized initial values needed here are computed next.

## 3. First integrate the second-line coordinates

With all first-line coordinates fixed, integrate the ordered $t$'s from the smallest up. An upper endpoint is exactly the next variable or infinity. The preceding primitive rule leaves rational functions of the first-line variables times words $I_\infty$ whose letters are among the $\lambda$'s and zero. The only rational denominators needed come from the original denominators, pole differences or individual poles. All $t$ integrations have added at most $n$ letters in total.

Now eliminate first-line variables from smallest $Z$ to largest. To convert an $I_\infty$ word to words in the current $Z$, formula (6) uses just (4) and (5). For the initial constant at $Z=0$, its letters divide into a bounded set independent of $Z$ and large ones
$$
                     a(Z)=\xi q^{\pm1}/Z+O(Z).
$$
For a word $w$ take each split into an initial segment $v$ and a final segment $u$ for which $v$ has no large letter. The constant is
$$
   \sum_{w=vu,\ v\ \mathrm{bounded}} I_\infty(v)\ I_\infty(\overline u),
 \tag{7}
$$
where $\overline u$ replaces bounded letters by zero and large letters by $\lim_{Z\downarrow0} Z a(Z)$. A scalar bar here denotes this scaling operation only.

To prove (7), split the positive path at $Z^{-1/2}$. On the first part any large letter costs at most a constant times $\sqrt Z$ after integration, up to powers of $\log Z$. The other letters supply at most logarithmic growth. For the second part put $t'=Zt$. Its lower endpoint is now $\sqrt Z$. A bounded letter may be replaced by zero there, since the difference of the two differential kernels is bounded in absolute value by $C Z\,dt'/t'^2$ for $t'\ge\sqrt Z$. A large letter after scaling can be replaced by its nonreal limit with an error bounded by $C Z^2 dt'/(1+t')^2$. These estimates still give vanishing errors after any fixed number of other logarithmic integrations. Explicitly one can split the scaled path at one. From $\sqrt Z$ to one each other kernel has integral of its absolute value bounded by $C(1+|\log Z|)$. Beyond one invert the path, so the endpoint kernels have fixed logarithmic residue and the changed regular terms are uniformly small. The analogous bound at zero on the unscaled first part follows by splitting at one and regularizing leading zeros. The scaled upper cutoff contributes only an additive $\log Z$ in its logarithm. The intermediate limits have logarithms $\pm\tfrac12\log Z$. In the product of these expansions no negative powers of $Z$ occur. Keeping just the zeroth log coefficient gives (7).

The second factor of (7) has letters zero or $\pm q^{\pm1}$. Split again at one and invert the upper interval. Reversing its variable order and using
$$
 \frac{dt}{t-a}=-\frac{dw}{w}+\frac{dw}{w-1/a},
                 \qquad t=1/w
$$
with the second term omitted for $a=0$, gives ordinary regularized words on $(0,1)$ in the same letter set. This also handles an $I_\infty$ with only zeros. The first factor of (7) remains of the original type with fewer first-line variables.

## 4. Eliminate the ordered first-line variables

At each step the current integration variable satisfies $0<Z<Z_{\rm next}$, with $Z_{\rm next}=1$ at the last step. Retain fixed letters $i^a q^h$, zero, and moving letters
$$
               \kappa Z_j^\epsilon,\qquad
               \kappa=\pm q^{2d},\quad \epsilon=\pm1
$$
with $Z_j$ among the remaining variables. The operations above produce the following input for each step.

* Rational functions with factors among the coordinates, individual letters and differences of letters.
* Words at infinity with letters from (3) in the remaining variables or zero.
* Words with endpoint $Z$ and the fixed and moving letters just described. Multipliers may also include constants already evaluated on $(0,1)$.

Use (6) and (7) for the second kind. For the third kind use (6) again. Its regularized constant at $Z=0$ is especially simple. Rescale the path by its upper endpoint. A letter equal to zero or $\kappa Z$ becomes $0$ or $\kappa$. Every other nonzero letter goes to infinity, so any word containing one of these has zero constant. Indeed the corresponding rescaled differential is bounded by a constant times $Z$ on the unit interval. Any endpoint logarithms from the change of cutoff are polynomials in $\log Z$ with constant term given by the unit-interval prescription. There are no interior singularities on any of these paths. The modulus of every moving letter in a word of endpoint $Z$ is at least $Z$. A positive letter of modulus exactly $Z$ is just the endpoint, and fixed nonzero letters have modulus one.

For precision, the following list checks all collisions arising from the rational functions, (6), the primitive rule and evaluation at the next endpoint.

1. A moving letter on one variable equal to a moving letter on another gives $Z_i=\kappa Z_j^{\pm1}$ of the same kind by dividing their phase factors and possibly inverting.
2. Equality between a moving letter and a fixed letter gives a fixed $i^a q^h$ after solving for the variable.
3. Two letters on the same variable with the same exponent either coincide identically or differ by a nonzero constant times that coordinate power. With opposite exponents one solves $Z_i^2=\pm q^{2d}$, whose two roots are already fixed letters of the allowed kind.
4. Zero and infinity give only coordinate factors. A moving endpoint is itself included with $\kappa=1$. Replacing $Z$ by $Z_{\rm next}$ preserves the list.

Thus after partial fractions in $Z$ every simple pole is fixed, zero, or moving on a **later** variable. Repeated poles are integrated by the primitive rule. No additional splitting inside the ordered cell is needed. If a pair of letters is identically equal, combine their rational powers before dividing and use the equal-letter rule in (6). At a special angle impose the actual phase equalities before running the algorithm. Equivalently, away from the finite set of relevant root-of-unity coincidences the calculation uses a formal $q$.

Here is the exponent count. Initially (4) gives moving exponents of absolute value at most two, fixed exponents at most one. If the current bounds are $M$ and $M-1$ respectively, taking differences for the next step gives moving exponents at most $2M$ and fixed ones at most $2M-1$. The square roots in case 3 have exponents at most $M$. Terms from (4) at later steps also obey these bounds. After the first step $n-1$ further steps suffice. When a moving letter becomes constant by rescaling at zero or setting the last endpoint to one, its exponent is at most $2^n$. This gives (1). One can keep differences generated by the primitive and endpoint operations unexpanded until the **next** variable is eliminated. More explicitly, label the available letters in the current variable after collision factoring as the present list. The rational integration in that variable requires only differences of this list. Those same differences, or differences with the moving endpoint, are the inputs to the next step. Differentiating a word there takes differences of the same list, so only one doubling per remaining variable is required.

In each step the expansion by (6) preserves the weight budget, the actual one-dimensional primitive adds at most one, and endpoint expansions can only preserve or lower it. On the final interval shuffle products into single words and remove singular endpoints by the shuffle rule. This proves the weight bound $2n$ and the finite reduction. All limits recover the original integrals. For the positive densities this follows by successive integration. For their angular derivatives apply the dominating positive bound from Section 1. In particular, regularized constants introduced during partial fractions cancel to the ordinary integral in each variable before the next integration takes place.

## 5. Two checks of the reduction

[Letter and order checks](checks.py) · [One complete integration](quadrant.py) · [Receipt](checks.json)

The symbolic checks verify (3) and (4) with both signs and both pole choices. They enumerate the order cells for every second order through $n=5$ and follow the full enlarged phase lists for seven elimination steps. The latter checks include same-variable square roots and reflection closure at a perpendicular crossing.

For a scalar check, keep a **single quadrant** of (3), with a jet of arbitrary order $m-1$. Its integral, still with $\pi$ removed from the denominator, must be
$$
                  \frac{\pi}4+\frac{\xi(\pi-2\theta)}4
$$
by the angular width of the two half-plane conditions and radial symmetry. Here is how this value occurs from the moving letters. Put $w=Z^2$, $\eta=q^2$ and
$$
 \Lambda(w)=\log(-\lambda_+)-\log(-\lambda_-)
$$
with the two principal logarithms. The normalized coefficient of $\Lambda$ after the $t$ integral, divided by $i\xi$, is
$$
 P'(w)=\frac m4\binom{2m}m\frac{w^{m-1}}{(1+w)^{2m}},
 \qquad P(0)=0,\qquad P(1)=\frac14.
$$
Indeed the order-$h$ coefficient at $\lambda_+$ in the $t$ partial fractions, before the prefactor of (3), is
$$
 (-1)^{m+1-h}\binom{2m+1-h}{m+1-h}
                (\lambda_+-\lambda_-)^{h-2m-2}.
$$
At the other pole multiply by $(-1)^h$. For $h=1$ use the logarithms and for $h\ge2$ use $(-\lambda_\pm)^{1-h}/(h-1)$. Integration by parts of $P'\Lambda$ gives the boundary contribution $\pi/4$ after restoring $i\xi$, since $\Lambda(1)=-i\xi\pi$. The remaining rational function before restoring $i\xi$ is
$$
 -P(w)\Lambda'(w)
 -\frac m4\sum_{d=1}^m\frac{\binom{2m-d}{m-d}}d
 \frac{w^{m-1}}{(1+w)^{2m-d}}
 \left[\left(\frac{1-\eta^{-1}}{1-w/\eta}\right)^d
       -\left(\frac{1-\eta}{1-\eta w}\right)^d\right].
$$
Here $\Lambda'=1/(w-\eta)-1/(w-\eta^{-1})$. The script checks symbolically over $\mathbb Q(\eta)$ for $1\le m\le8$ that the simple-pole part is $-\Lambda'/4$ and that the integral of the remaining higher poles is zero. Using $\Lambda(1)-\Lambda(0)=i(\pi-2\theta)$ gives precisely the required term. At $\eta=-1$ the two entries of each bracket cancel directly. This tests the change of variables, powers, endpoint signs and moving logarithms at generic angle. It does not enumerate the hyperlogarithm expressions for multiple exchanges.

~~~sh
python3 -B checks.py | cmp - checks.json
~~~
