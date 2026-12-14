# Exact integral recursion for an arbitrary marked chain

Take the [successive one-vertex contributions](marked_blocks.md#a-signed-physical-contribution-in-every-even-size)
with the last vertex marked. Keep three slots for the current
corners. Record in order the slot replaced by each new interior
point when descending to the next triangle. This word has length
$h-1$ and a turn is a change of slot.

**Theorem.** For every word, including arbitrary successive turns,
the full positive single-disk mass and every monomial moment in
the face areas are convergent sums of nonnegative rational
numbers. The construction below gives two-sided rational
approximations of any prescribed accuracy. The state passed from
a triangle to its parent consists of six real numbers subject to
one normalization. No shape or scale integral is required for
a finite approximation.

At six, write $S_6$ as in the [block calculation](marked_blocks.md),
with the disk signs included. We obtain
$$
 -\frac{117271660580089313}{10^{24}} < S_6
       < -\frac{38202616220108}{10^{24}}.                       \tag{1}
$$
In particular this treats all 216 multiple-turn chains in addition
to the [27 with at most one turn](side_change.md). The bound on
the magnitude from above is smaller than $1/114$ of the earlier
$3/224000$. This is the sum of all **243 chains** in $D_6(1)$.
The other 1,185 marked disks and the lower insertions in
[the recursion](marked.md) are separate.

## Retain the mark in the electrical network

For an integrated suffix of size $n$ keep its internal positions
and independent gamma variables, but divide out the total $R$
of those variables. By homogeneity $R$ has gamma shape $n/2$
and rate one independently of everything retained, even after
imposing the spoke inequalities. Multiply the suffix conductances
by $2R$ and eliminate all interior vertices **except** the mark.
The mark now has total conductance one. In fact its original
grounded resistance is $2R$ by the block formula, where the
summands $s_i^2/\lambda_i$ are twice the gamma variables.
Write $s_i$ for the three resulting conductances from the mark
to the corners, and $H_{ij}$ for the three between corners.
Only increments due to the suffix are included. The $s_i$ sum
to one and give the barycentric shares of the mark. Every
$H_{ij}$ is nonnegative by star elimination. At size one the
$s_i$ are uniform simplex shares and $H=0$.

Suppose corner $A$ of the suffix becomes the vertex of the
next outer star. Name the other two $B,C$. For any corner
define
$$
 d_i=s_i+\sum_{j\ne i}H_{ij},\qquad \rho_i=s_i^2/d_i.
$$
These variables satisfy $0<\rho_i\le s_i$.
Indeed eliminating the mark adds $s_i s_j$ to $H_{ij}$,
so for the [prefix attachment](turn_marked.md#attaching-an-arbitrary-continuation)
one has $RK=(d_A-s_A^2)/s_A^2$ and
$\rho_A=1/(1+RK)$.

Draw $t$ of beta parameters $(1/2,n/2)$ and independently
draw simplex shares $X=(X_A,X_B,X_C)$ of density
$(n+1)(n+2)X_A^n$ in the first two shares. Put
$$
 d=d_A,\qquad q=t\rho_A,\qquad M=1-q,\qquad
 \alpha_i=(1-t)X_i+\frac{t H_{Ai}}d,\qquad H_{AA}=0.
$$
The position shares of the outer star are
$$
   x_A=\alpha_A/M,\qquad
   x_i=(\alpha_i+t s_A s_i/d)/M\quad(i=B,C).
$$
For this step **multiply the integrand** by
$$
        \frac{\sqrt{\rho_A}}{(n+1)(n+2)}
                 \left(\frac{1-t}{M}\right)^{n/2+3}.           \tag{2}
$$
The new numbers in the same slots are
$$
 \begin{aligned}
 s'_i&=\frac{s_A\alpha_i+\mathbf1_{i\ne A}s_i}{M},\\
 H'_{ij}&=\frac{d\alpha_i\alpha_j/t+
             \mathbf1_{i,j\ne A}H_{ij}}{M}\qquad(i\ne j).
 \end{aligned}                                                 \tag{3}
$$
Scale all suffix face areas by $x_A$ and add $x_B,x_C$ as
the two newly exposed faces. At size one start with the three
areas $s_i$ and mass $1/2$. Apply the steps in reverse word
order. The final expectation includes all factors (2) and
this initial mass, with the common sign $(-1)^{h(h+1)/2}$
restored only at the end.

For the proof, before restriction the fraction $q$ of the
outer gamma variable in the new total has the beta law used
for $t$. In units with the new resistance one, the suffix
conductances are divided by $M$, and the outer effective star
has total $s_A^2/q=d/t$. The two spokes to $i=B,C$ must
strictly exceed $(H_{Ai}+s_A s_i)/M$. These inequalities leave
a simplex precisely for $q<\rho_A$, and the displayed $x_i$
parametrize it with scale $(1-t)/M$. Its Jacobian is the
square of this scale. The $n$ suffix positions supply $x_A^n$,
and changing $q$ to $t$ contributes
$\sqrt{\rho_A}(M/(1-t))^{n/2-1}$ relative to the given beta law.
This proves (2).

The actual three new spokes after subtraction are
$d(1-t)X_i/(tM)$. Keeping the mark, the old corner $A$ has
incident conductances $d\alpha_i/(tM)$ towards the new
boundary and $s_A/M$ towards the mark, of total $d/(tM)$.
Eliminating it proves (3) directly. For a normalization check
at $n=1$ take $s=s_A$ of density $2(1-s)$. The average of
$\sqrt s(1-st)^{-7/2}$ is $8(1-t)^{-3/2}/15$ by the beta
integral. Multiplying by $(1-t)^{7/2}$ and averaging over $t$
gives $(8/15)(3/8)=1/5$, the required two-vertex fraction.

## Nonnegative rational series with certified remainders

The product of all constant mass factors is
$1/(h!(h+1)!)$. The remaining factors and the face areas are
probabilities. The following expansion works without imposing a
lower cutoff on any share. It describes finite polynomials in
the independent simplex and beta coordinates by the outcomes of
elementary trials. Sum both outcomes with their probabilities
when evaluating a finite polynomial. No random sampling is used.

Normalize the six numbers together to sum one. Thus
$b_i=Zs_i$, $c_{ij}=ZH_{ij}$ with $Z=1/(1+\sum_{i<j}H_{ij})$.
To select among quantities in $[0,1]$ in proportion to their
values, choose an index uniformly and test its quantity, repeating
on failure. Products are conjunctions of conditionally independent
tests. A complement interchanges the outcomes. All divisions
below are implemented by proportional selection, with positive
total at each interior input.

1. The $s_i$ are selected among the $b_i$. Put
   $D=b_A+c_{AB}+c_{AC}$. This is an event on the six normalized
   outcomes. Produce $\rho_A$ by the product $s_A(b_A/D)$.
   Select the three $\alpha_i$ with extra failure allowed.
   With probability $1-t$ use $X$. Otherwise select among
   $b_A,c_{AB},c_{AC}$, failing for the first and assigning
   the others to $B,C$. The position shares $x_i$ are also
   direct selections. With probability $1-t$ use $X$, otherwise
   use that same three-way selection, routing its $b_A$ branch
   to a draw from $s$ that fails at $A$. Repeat the whole position
   trial on failure, whose probability is $t\rho_A$.
2. For the new normalized six outcomes use the numerators
   $$
   t b_A\alpha_i+t\mathbf1_{i\ne A} b_i,\qquad
   D\alpha_i\alpha_j+t\mathbf1_{i,j\ne A} c_{ij}.
   $$
   Select among the nine individual summands and group the
   successes. Their sum is positive by (3). This implements
   precisely the new normalization.
3. To test $(1-t)/M$ select between $1-t$ and $t(1-\rho_A)$,
   using the first outcome. To test $\sqrt x$ for any positive
   probability $x$, repeat the $x$ trial to first success.
   After $k$ failures accept with the rational probability
   $\binom{2k}k/4^k$. Its total acceptance probability is
   $x\sum_{k\ge0}\binom{2k}k(1-x)^k/4^k=\sqrt x$.
   This implements both possible square roots in (2).

For any fixed number of elementary decisions, enumerate all
finished success and failure paths within the budget. Each path
has probability a rational constant times a monomial in the
independent shares, $t$ and $1-t$. Their expectations are
rational by simplex and beta moments, including the half-integral
parameters of $t$. Use fresh trials conditional on **the same**
base shares at every reuse of a probability. The success sum
is a lower bound, and one minus the failure sum an upper bound,
before the constant mass factors. Their difference is the exact
unfinished probability. At every interior input each repetition
terminates almost surely, by induction from the inner triangle
outwards. Dominated convergence gives a vanishing difference,
so increasing the budget to the requested accuracy terminates.
The increments of the lower bound give the asserted rational
series. The argument applies to products with any nonnegative
integer powers of face areas.

## Faster finite lower bounds

For (1) we avoid the full path enumeration. Let $D_*=\max_i d_i$
in the original normalization. From (3),
$$
       M d'_i=\mathbf1_{i\ne A}(s_i+H_{BC})
                  + (d/t)\alpha_i(1-\alpha_i).
$$
Indeed $\sum\alpha_i=1-ts_A/d$. Thus
$D'_*\le D_*(1+1/(4t))/M$.

Suppose $r$ further outer steps after this one have a conditional
lower bound $P(s)/(D'_*)^{r/2}$ evaluated at $s'$, with $P$
a polynomial of nonnegative coefficients. Here we omit all
constant mass factors. Starting at $r=0$ take $P=1$. For
$r\le n+6$ the next lower polynomial is
$$
 P_{\rm new}(s)=s_A\,\mathbb E\left[
  (1-t)^{n/2+3}\left(\frac{4t}{1+4t}\right)^{r/2}
  P\big(s_A(1-t)X+(0,s_B,s_C)\big)\right] .                  \tag{4}
$$
The denominator becomes $D_*^{(r+1)/2}$. Indeed (2) gives
$s_A/\sqrt d\ge s_A/\sqrt{D_*}$, the remaining power
$M^{r/2-n/2-3}\ge1$, and the new shares dominate the argument
of $P$ coordinate by coordinate. This applies at every step
through six. At the initial star $D_*\le1$.

For a term with extra $(1-t)^k$ in $P$, the lower coefficient
used for the $t$ average is
$$
 \frac{2^r}{5^{r/2}\mathrm B(1/2,n/2)}
 \sum_{j=0}^{32}\frac{(r/2)_j}{j!}(4/5)^j
     \mathrm B((r+1)/2,n+3+k+j).
$$
This truncates the positive expansion at $1-t=0$. In denominators
use $2236068/10^6$ above $\sqrt5$ and the upper
[alternating arctangent bound](side_change.py) for $\pi$.
The $X$ averages are ordinary simplex moments. The replay
propagates (4) for every multiple-turn word individually.

## Bounding the aggregate from above

Let $T_h$ and $V_h$ denote positive masses of the words with
exactly one turn and with at least two turns, respectively,
in this section only. In a multiple-turn word take the initial
constant run of length $p$, leaving a suffix of size $n=h-p$
with at least one turn. For any given such suffix there are two
choices of the initial slot, distinct from the first suffix slot.
The [prefix integration](turn_marked.md#attaching-an-arbitrary-continuation)
contributes $J_p(n)F_{p,n}(\rho_i)$ conditional on the suffix.
Here $J_p(n)$ is the fixed-side terminal moment. As in
[the beta expansion](side_change.md#positive-series), put
$a=p/2$, $c=n/2$, $b=n+(p+3)/2$ and
$$
 F_{p,n}(x)=\sum_{j\ge0} w_j x^{a+j},\qquad
 w_0=\frac{\mathrm B(a,b+1)}{\mathrm B(a,c)},\qquad
 \frac{w_{j+1}}{w_j}=
 \frac{(a+j)(a+c+5/2+j)}{(2a+2c+5/2+j)(j+1)} .
$$
Only independence of the suffix gamma total is needed in this
expansion. The weights are positive and sum to one. For the two
allowed slots $\rho_i+\rho_j\le s_i+s_j\le1$. Consequently
$$
 V_h\le\sum_{n=3}^{h-1} J_{h-n}(n) C_{h-n,n}(T_n+V_n),          \tag{5}
$$
where $C_{p,n}$ bounds $F_{p,n}(x)+F_{p,n}(1-x)$ on $[0,1]$.
For $p\ge2$ use $C_{p,n}=1$ since $x^{a+j}\le x$.

For $p=1$ take $C_{1,3}=1016/1000$, $C_{1,4}=1027/1000$,
$C_{1,5}=1037/1000$. Here is a rational check. Keep the first
$N=36,24,24$ weights respectively, using the lower bound on
$\pi$ in denominators to round these weights up. Assign the
remaining mass to index $N$. The remainder is positive in each
case, and moving weight to smaller indices gives an upper bound.
Use $x=t^2/(1+t^2)$ for $0\le t\le1$, sufficient by symmetry.
For the resulting weights $v_j$ the polynomial to test is
$$
 C_{1,n}^2(1+t^2)^{2N+1}-
 \left(\sum_{j=0}^N v_j(1+t^{2j+1})(1+t^2)^{N-j}\right)^2 .
$$
On each dyadic interval rescale to $[0,1]$, substitute $y/(1+y)$
and multiply by $(1+y)$ to the polynomial degree. Nonnegative
coefficients suffice. Bisect only if this fails. The test passes
with four, three and two intervals respectively.

For $T_h$ use six copies per pair $p+n=h$. At $n=2$ apply the
[closed values](turn_marked.md), and at six use the full
[27-disk enclosure](side_change.json), subtracting the three
fixed-side contributions. At $(p,n)=(1,3),(2,3),(1,4)$ use the
[same moment enclosures](side_change.md#rational-enclosures-by-interpolation)
with six outer weights and eight interpolation nodes. In the
odd-size cases a factor $1/\pi$ occurs in the $Z_n$-shifted
moment precisely for $p$ odd and $n$ even. Indeed an odd shift
in doubled exponents leaves one unpaired odd index among
$1,\ldots,n-1$ in that case. The outer weight $w_0$ has a
factor $1/\pi$ only for $p,n$ both odd. These follow directly
from the half-integer gamma formula.

## Checks and totals

The [program](chain_state.py) constructs the actual positive
spokes for all 243 words at rational interior controls. At each
of the five steps it eliminates the entire interior except the
mark from the full network matrix and compares all six entries
with (3). It checks the square of the weight (2) against the
original beta and position Jacobians. The [receipt](chain_state.json)
gives the resulting digest and the two bounds after grouping by
turn counts. In units of $10^{-24}$ the positive multiple-turn
masses are enclosed as follows.

| Size | Words | Lower | Upper |
|---:|---:|---:|---:|
| 4 | 12 | 761856471687284619 | 74399959084157964570 |
| 5 | 60 | 1759640174367983 | 3725260918763078096 |
| 6 | 216 | 1141342870108 | 117202052204859313 |

Adding $T_6+3J_6(0)$ once and restoring the sign gives (1).

~~~sh
python3 -B chain_state.py | cmp - chain_state.json
~~~
