# Forcing regularity with rectangular blocks

**[P]** Consider any finite occupation in the
[polynomial count](continuation.md). At fixed $k,h>0$
the occupation can be enlarged so that the resulting
solution passes every [inner-spectrum test](inner.md).
The cost estimate below lets us compute the leading
[regular vacuum entropy](entropy.md) even without global
regularity of the original occupation.

Let $m\ge1$ bound the number of different mobile intervals
in **any one orbit**, counting each interval type once,
regardless of the number of copies. Take $m$ additional
first-node-rich odd intervals indexed by distinct $s_i>0$,
of ranks $(s_i,s_i-1)$. We use the following sufficient
conditions.

* Each $k+hs_i$ is divisible by a prime $P_i>2m^3$.
  It divides neither $h$ nor any other $k+hs_j$. It
  divides no nonzero $k+hs$ of the original occupied odd
  intervals.
* Every $s_i$ exceeds twice the maximum mobile length
  in pairs plus two.

Then **every** choice of the new centres gives a regular
solution. To prove it we only need the sufficient tests
on the two initial rows and their adjacent links.

## The shift as a rational function of a spectator

Keep the coordinates of [the collision matrix](inner.md).
For a new spectator with index $s$, let $x$ be its leftmost
first-node value in the common coordinate. Its first-node
values are $xp^{2j}$, $0\le j<s$, and its second-node values
are $xp^{2j+1}$, $0\le j<s-1$. In a mobile orbit represented
by $\omega$, the additional term in the force (3) there
telescopes to a boundary contribution.

For an $f$ interval on $v+1,\ldots,w$, its first-node
sites have values $\omega p^{2j}$ for $v<j\le w$,
and the second-node sites have the same values multiplied
by $p$. The two external sums in (3) pair term by term
except for the spectator's **first** value $x$.
With $\ell=w-v$ the change of the diagonal at every
site of this interval is

$$
\begin{aligned}
 \frac{1}{h\ell}
 \sum_{\substack{v<j\le w\\\mathrm{pairs}}}
 K\left(\frac{x}{\omega p^{2j+1}}\right)
 =
 \frac{1}{h\ell}\left(
 \frac1{x/(\omega p^{2v+2})-1}
 -\frac1{x/(\omega p^{2w+2})-1}
 \right).
\end{aligned}
\tag{1}
$$

Here $K(z)=1/(pz-1)-1/(z/p-1)$. For a $g$ interval on
$u+1,\ldots,w$ the second-node sites lie one step to
the left. Only the spectator's **last** first-node value
$xp^{2(s-1)}$ remains. With $\ell=w-u$ the change is

$$
 \frac{1}{h\ell}\left(
 \frac1{xp^{2(s-1)}/(\omega p^{2u})-1}
 -\frac1{xp^{2(s-1)}/(\omega p^{2w})-1}
 \right).
 \tag{2}
$$

No two intervals of a given direction use the same endpoint,
since their weights have at most two preimages.
The two sets of poles in (1) and (2) are disjoint too.
The midpoint of the $f$ pole exponents is $C_f+1$,
and of the $g$ pole exponents $C_g-1-2(s-1)$, with
$C_f-C_g=2k/h$ by the centre equations. The half-widths
are the two lengths. This proves disjointness by the
assumed size of $s$.

## Varying the centres

First treat the $m$ leftmost values as independent variables.
For an orbit with $d\le m$ different intervals, any one
of the $m$ variables moves all $d$ diagonals by rational
functions with pairwise disjoint simple poles. Their
derivatives are linearly independent functions. Hence
the derivative vectors span the $d$-dimensional space
as the variable moves. Choosing the first $d$ variable
values successively to increase the span gives full
Jacobian rank. The diagonal shifts therefore have
Zariski-dense image.

For independent diagonal shifts all the tests hold
generically. Indeed, send the different shifts to infinity
on distinct linear rays. In each cluster the active labels
are distinct by Hermite simplicity. The eigenvalue for a
given label is its shifted diagonal plus a correction
tending to zero, by ordinary simple-eigenvalue perturbation
after dividing the whole matrix by the large parameter.
At neighbouring sites a label present in both has the
same shift, with diagonal difference fixed by (2) of
[the inner calculation](inner.md), neither zero nor one.
Thus the discriminants and shifted resultants are nonzero
rational functions of the $m$ variables.

For a fixed first displacement and site, the discriminant
is a polynomial of total degree at most $m(m-1)$ in
the shifts. A two-site resultant has degree at most $m^2$.
For example this follows by writing it as the determinant
of the difference of the two matrices on a tensor product,
shifting one by the identity when needed. For the
discriminant one can also scale all entries of a
characteristic matrix and count the squared eigenvalue
differences. Clearing the at most $2m$ simple poles per
variable in (1)–(2) therefore gives a nonzero numerator
of degree at most $2m^3$ **in each variable separately**.
There is no need to multiply the tests.

## Imposing the actual centre equations

The centre $z_i=x_i p^{s_i-1}$ obeys

$$
 (\xi_1(z_i/\sqrt P)^{k+h})^{s_i}
 (\xi_2 z_i^{-k})^{s_i-1}=1 .
$$

Over the rational-function field of the sources, all
original centres use powers of $\xi_1,\xi_2$ with denominators
dividing $h$ or some original $|k+hs|$. Take the constant
field algebraically closed, including all the Hermite
roots. The exponents of the new $x_i$ on the two sources are

$$
 -\frac{s_i}{k+hs_i},\qquad
 -\frac{s_i-1}{k+hs_i}.
$$

At least one exponent has a denominator divisible by $P_i$,
since consecutive integers are coprime. All other centres
have both denominators prime to $P_i$. It follows that
monomials in the new $x_i$ with individual powers from
$0$ through $P_i-1$ are linearly independent over the
original monomial field. To check this, clear denominators
in the old variables. Two distinct tuples of powers differ
at some $i$ by a nonzero integer of absolute value below
$P_i$. Their exponent pairs then differ by a fraction with
a denominator divisible by $P_i$ in at least one coordinate.
No Laurent monomials from the two groups can cancel.

Every nonzero test numerator therefore stays nonzero on
the actual new centres. This applies separately to every
orbit and every test. The odd intervals themselves are
regular by the prefix proof. No choice of a singular
localization contour enters the argument.

[Exact algebra checks](entropy.py) · [Use at large rank](entropy.md)
