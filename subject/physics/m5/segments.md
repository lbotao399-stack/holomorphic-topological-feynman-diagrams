# Which ground-state charges come from integer M2 segments?

Take the [rank-exchange quotient](rank.md) on $N\ge2$ sheets with $M\ge1$, $a=M/N$, $y/x=-(1+a)$. Remove the free centre. For a simple root $\alpha_i=e_i-e_{i+1}$ of the brane metric the [two oriented charges](M2_CHARGE.md) are $c\alpha_i$ on $z_1$ and $c'\alpha_i$ on $z_2$, where
$$
 c=-2\lambda_0y,\qquad c'=-2\lambda_0x,\qquad
 d=c+c',\qquad cc'=-\kappa,\qquad
 \frac{c}{d}=\frac{1+a}{a},\quad \frac{c'}{d}=-\frac1a .
$$
Both orientations are allowed as sources. The calculation counts **characters of ground-state zero modes**, with equal characters counted once. It uses only the charged Heisenberg factors. In an ordered product the leading field after extracting all pairwise powers and the common lattice sign is the exponential of the sum of the charges. This follows by Taylor-expanding the uncontracted exponential. Thus the source sum sets a Fock ground momentum. The test below selects such momenta whose top characters factor through the quotient. It imposes no assertion that the full Fock representation factors, or that all its ground states are physical operators of the interacting brane system.

## Integer test

For integers $r_i$ take charge $-c'\alpha_i$ with multiplicity $r_i$, and put $r_0=r_N=0$. A positive $r_i$ therefore reverses the incoming screening orientation. With $\beta_j$ the ground eigenvalue of $J_{j,0}/d$, the shifted roots of the [ground-state polynomial](zhu.md#the-finite-polynomial-equations) are
$$
 a\beta_j=r_j-r_{j-1},\qquad
 B_j=a(\beta_j-N+j)=a(j-N)+r_j-r_{j-1}.
$$
The stress tensor gives
$$
 h=\frac{1}{1+a}\left(
 \sum_{\substack{1\le i<N\\\mathrm{segments}}}(r_i^2-a r_i)
 -\sum_{\substack{1\le i<N-1\\\mathrm{adjacent\ segment\ pairs}}}r_i r_{i+1}
 \right).
$$
Indeed the squared norm of the root combination is twice the quadratic part of the numerator, and each simple root pairs to one with the Weyl vector $\rho_j=(N+1-2j)/2$.

Put $g=\gcd(N,M)$, $n=N/g$ and $m=M/g$. Take a ground character satisfying the full polynomial equation of [the zero-mode calculation](zhu.md). The following are equivalent.

* It has a realization with integer segments on either or both planes, with signs.
* It has one on $z_2$ alone.
* Every shifted root $B_j$ belongs to $\frac1n\mathbb Z$.

The first condition implies the last by the two ratios to $d$. Conversely the directed cycles consist of edges $+1,-m/n$. In each primitive cycle the $n$ starts of negative edges differ successively by $-m/n$ modulo one. They therefore occupy every allowed residue class once. For the $g$ cycles together, label the roots so that $B_j$ is congruent to $a(j-N)$ modulo one. The differences from these latter numbers are integers summing to zero. Their partial sums give exactly the required $r_i$. This also proves the exchanged condition on $M$ sheets since the positive endpoints are then in $\frac1n\mathbb Z$, and after reversing and dividing by $a$ they belong to $\frac1m\mathbb Z$.

For $z_1$ alone replace the integer difference by a multiple of $a+1$. The necessary and sufficient condition is equality of the following multisets modulo $m+n$,
$$
 \{nB_j:1\le j\le N\}=\{m(j-N):1\le j\le N\}\pmod{m+n}.
$$
Match the labels and take partial sums as above. In particular, when $g=1$, every step scaled by $N$ is congruent to $N$ modulo $M+N$. The cycle visits all residues once. The condition prescribes exactly the vacuum sequence of negative steps, which are consecutive in this order. The sum of roots fixes the translation. Only the vacuum character passes this test.

## Coprime ranks

For $g=1$ every allowed character has $NB_j$ integral. To see the translation explicitly, first place one start at zero. The successive starts are $-kM/N$ plus integers for $0\le k<N$, since only the negative steps have fractional length. Their sum differs from the required $-M(N-1)/2$ by an integer, so the correcting translation is an integer divided by $N$.

Labelling by the distinct residues modulo one is unique. Between the negative edge at $B_j$ and the next negative edge at $B_{j-1}$ there are only positive steps, possibly none. Here $B_0=B_N$. Reading the gaps cyclically gives
$$
 2r_i-r_{i-1}-r_{i+1}\ge0\quad (1\le i<N),
 \qquad M-r_1-r_{N-1}\ge0 .
$$
The left sides are exactly the positive-step counts, including the last cyclic gap. Conversely they sum to $M$ and construct the directed cycle. The inequalities make the sequence $r_i$ concave, so its zero endpoints imply $r_i\ge0$. Thus every character has a **unique** such nonnegative segment configuration.

For $N=3,M=4$ write $V_s=U_s/d^s$ as in [rank exchange](rank.md). The zero modes on the five possible configurations are
$$
 \begin{array}{c|c|c|c}
 (r_1,r_2)& h & V_{2,0} & V_{3,0}\\ \hline
 (0,0)&0&0&0\\
 (1,1)&-5/7&15/16&-15/16\\
 (1,2)&-3/7&9/16&-15/32\\
 (2,1)&-3/7&9/16&-21/32\\
 (2,2)&-4/7&3/4&-3/4
 \end{array}
$$
In particular the two equal-weight states are separated by a cubic zero-mode difference of $3/16$.

The [fusion calculation](fusion.md) identifies the corresponding simple modules and gives the [two independent ordered periods](channels.md) for the repeated sector.

## Lowest weight on the integer lattice

Define $\delta=1$ if $g$ is even and $m,n$ are both odd, and $\delta=0$ otherwise. The lowest weight among the integer characters is
$$
 \boxed{\displaystyle
 h_{\min}^{\mathrm{integer}}=
 \frac{N^2+M^2-N^2M^2-g^2+3g^2\delta}{24(N+M)} .}
$$
In particular, for the [relative central charge](rank.md),
$$
 c_L-24 h_{\min}^{\mathrm{integer}}
 =\frac{NM-N-M+g^2-3g^2\delta}{N+M}.
$$
These are weight statements. They require no modular hypothesis.

Write $q_j=r_j-r_{j-1}$. Completing the square gives
$$
 2(1+a)h
 =\sum_{\substack{1\le j\le N\\\mathrm{sheet\ metric}}}(q_j-a\rho_j)^2
       -\frac{N(N^2-1)a^2}{12},\qquad
 B_j+\frac{a(N-1)}2=q_j-a\rho_j .
$$
Choose the nearest integers to the $a\rho_j$. Without ties the reflection $j\mapsto N+1-j$ gives zero sum. A half-integer occurs precisely when $m(gn+1)\equiv n\pmod 2$, which is $\delta=1$. It occurs $g$ times, and half the choices must round each way to keep zero sum. Thus there are $\binom{g}{g/2}$ minimizing charge lists in the tied case. They all give the same unordered roots.

At $\delta=0$ the centred list consists of $g$ copies of the $n$ numbers
$$
 \frac{2i-1-n}{2n},\qquad 1\le i\le n .
$$
At $\delta=1$ take $g/2$ copies shifted by $1/(2n)$ and $g/2$ shifted by $-1/(2n)$. This follows by reducing the $n$ equally spaced residues modulo one into the interval $[-1/2,1/2]$. Each copy gives a primitive cycle by following each negative step with the unique number of positive steps needed to return to its interval of length one, taken half open and containing the copy. The lower bound from independent nearest integers is therefore attained in the allowed spectrum. The centred sum of squares is $g(n^2-1+3\delta)/(12n)$, giving the boxed expression.

## The two charge spectra at ranks four and six

At $(N,M)=(4,6)$ the two primitive cycles have pairs of negative starts separated by $3/2$ or $1/2$. Subtract the common mean $-9/4$. For the two cycles use centres $k/2,-k/2$, so the four centred entries are
$$
 \frac{k}{2}\pm\frac{i}{4},\qquad -\frac{k}{2}\pm\frac{j}{4},
 \qquad (i,j)=(3,3),(1,1),(3,1).
$$
The integer condition is $k\in\mathbb Z$. Use $k\ge0$ for equal cycles. Substitution gives the following table. The last column follows by reducing the four scaled starts modulo five for the $z_1$ test.

| Cycles | Weight | Additional condition if only $z_1$ is used |
|---|---:|---|
| $(3,3)$ | $(k^2-9)/5$ | $k=2,3\bmod 5$ |
| $(1,1)$ | $(k^2-11)/5$ | $k=1,4\bmod 5$ |
| $(3,1)$ | $(k^2-10)/5$ | $k=0\bmod 5$ |

Of the [two intersections](zhu.md#the-first-pair-with-a-common-divisor-and-neither-rank-dividing-the-other) only the one at $h=-2$ is on the lattice. It is counted at $(1,1),k=1$ and $(3,1),k=0$. The other weight $-7/4$ would require a half-integral $k$. Hence with $q$ now counting conformal weight, the series of distinct integer ground characters is
$$
 \sum_{\substack{k\ge0\\\mathrm{equal\ cycles}}}
    \left(q^{(k^2-9)/5}+q^{(k^2-11)/5}\right)
 +\sum_{\substack{k\in\mathbb Z\\\mathrm{different\ cycles}}}
    q^{(k^2-10)/5}-q^{-2}.
$$
The lowest weights for $z_2$ and $z_1$ alone are respectively $-11/5$ and $-2$. No oscillator degeneracies enter this counting.

Run `python3 -IB segments.py | cmp - segments.log`. [Integer enumeration](segments.py) checks the gap inequalities against the independent cycle construction, evaluates the full zero-mode tail, and compares the lattice test with actual segment assignments. The [values](segments.log) include 532 minimizing charge lists for 165 rank pairs and all three families through $|k|=12$.
