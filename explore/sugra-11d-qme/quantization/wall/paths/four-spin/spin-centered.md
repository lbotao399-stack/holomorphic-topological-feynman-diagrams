# The saturated contact in the centered symbol

Use the [spinor complex](spin-deficit.md) at determinant eleven,
with $R=2a+m$ for $a$ cyclic factors and $m$ open paths. Write
$A$ for the skew field and $\rho$ for its spin action. Retain
all formal Clifford grades temporarily. Use the centered momentum
$\zeta=(r_2-r_1)/2$ for the two spinors of momenta $r_1,r_2$,
eliminating their sum by integration by parts. This is the Weyl
symbol. Negative formal transpose requires $m-l$ odd at each
homogeneous degree $l$ in $\zeta$. This convention changes no
highest-order symbol or earlier filtration.

Let $C_I$ be left multiplication by $\rho(\partial_I A)$,
retaining only the part raising $R$ by one. Here $I$ is a
nonempty symmetric multi-index on the five spatial directions,
and the multiplication includes the odd jet coefficient.
Thus $C_I$ wedges a new singleton or closes a single existing
path. In particular it includes the same-path contraction with
the physical Clifford coefficient. Put
$$
 O_i=\sum_{\substack{\alpha\ge0\\ |\alpha|\ \mathrm{even}}}
       \frac{C_{i+\alpha}\partial_\zeta^\alpha}
            {2^{|\alpha|}(|\alpha|+1)\alpha!} ,
$$
where $i+\alpha$ adds the unit multi-index in direction $i$.
Only finitely many terms act on each polynomial.

## Two occurrences of the same operators

The $C_I$ anticommute. Indeed the full anticommutator with the
odd coefficients is the commutator of the two spin matrices on
polarized labels, thus one Lie action, raising $R$ by at most
one. The term raising $R$ by two vanishes. Consequently the
$O_i$ anticommute as well. On the associated space the five
$C_i$ for first jets act freely as exterior generators on
matchings without first-jet singleton paths. This follows
by triangular change from the [ordinary exterior basis](spin-deficit.md#keeping-the-primitive-below-the-contact-threshold):
a closure term has fewer open paths than the leading exterior
product. Spectator cycles can already contain any jets.
Changing $C_i$ to $O_i$ is again triangular, lowering $l$ by
at least two in every extra term.

Write $D$ for the part of $d_S$ raising $R$ by one. Then, up
to one common nonzero sign fixed by where the odd coefficient
is placed,
$$
                  D=\sum_{i=1}^{5} O_i\partial_{\zeta_i}.          \tag{1}
$$
The sum is the evaluation on the spatial directions. Indeed a
new gauge jet of momentum $p$ on the spinor flags translates
the relative symbol by $p/2$ and $-p/2$ on the two sides.
The signs are opposite by skew transpose. At highest $R$ left
and right multiplication agree after moving the odd coefficient
into the common order, since their difference is the infinitesimal
skew action on the old paths. Thus only the difference of the
two translations occurs. For an odd multi-index size $|I|$
the coefficient of $C_I\partial_\zeta^I$ in (1) is
$$
       \sum_{\substack{1\le i\le5\\ I_i>0}}
           \frac{1}{2^{|I|-1}|I| (I-e_i)!}
             =\frac{1}{2^{|I|-1} I!},
$$
where $e_i$ is the unit multi-index. This is exactly the odd
translation difference. Scalar transport and ordinary gauge
splitting do not raise $R$.

For the other occurrence take the pure hexagon $B$ on a
degree-twenty-six marked spinor insertion $M$ with $R=17$.
Let $[\ ]_{0}$ mean to take Clifford degree zero, set
$\zeta=0$, and take the scalar spin trace in the prescribed
dimension. The saturated contact has the implication
$$
            [O_1 O_2 O_3 O_4 O_5 M]_0=0
               \quad\Longrightarrow\quad \pi_{11}B M=0 .        \tag{2}
$$
No normalization of the contact is changed. A transport site
would leave $R\le21$ after the five insertions, too small for
eleven traces. With five skew entries only the terms raising
$R$ at all five multiplications can contribute. Their ordinary
matrix order is immaterial after extracting the ordered ghost
coefficients. In particular changing an adjacent order inserts
a commutator and loses one unit.

Use the [ordered simplex](../oriented.md#the-simplex-identity)
with the marked site at zero. At fixed order, with momenta
$p_j$ on the other five sites, the centered incoming momentum
at the mark is
$$
                \sum_{j=1}^{5}(s_j-1/2)p_j ,
$$
up to common reversal. Here $s_j$ are the cumulative fractions
of the six heat intervals, in increasing order. This follows
by substituting $p_0=-\sum_j p_j$ into the zero-mean current
solution and shifting the incoming current by $p_0/2$. The
determinant on the other five momenta changes sign under
permutation, canceled by the ordered odd arguments. The
permutations therefore fill the full cube of the five fractions.
Every ordinary skew site receives a first derivative from this
determinant. At its direction $i$, averaging the remaining
translation over that fraction gives exactly
$$
   \int_{-1/2}^{1/2}
        \sum_{\alpha\ge0}\frac{t^{|\alpha|}}{\alpha!}
            C_{i+\alpha}\partial_\zeta^\alpha\,dt=O_i .
$$
The alternating determinant orders the five operators with
their exterior signs. Thus the scalar coefficient in (2)
gives the saturated terms up to the common hexagon factor,
before the cyclic Lie projection. This also proves (2) on
arbitrary old coefficient jets: the current at the mark uses
only the new momenta once the sum of the spinor momenta is
eliminated.

## The first two primitive levels

Express a source using the $O_i$ basis on matchings without
first-jet singleton paths. Equation (1) is then the ordinary
Koszul differential in that basis, because the basis change
commutes with every $\partial_{\zeta_i}$. Let $x$ denote the
number of $O_i$ factors. On $x+l>0$ use the inverse Koszul
replacement of one such factor by its momentum variable,
dividing by $x+l$ and by the common coefficient of (1).
Call this map $H$. Then $DH+HD=1$ on this subspace.
The operation respects transpose, since each change from the
ordinary first-jet basis lowers $m$ or $l$ by even numbers.
Every term of the image of $H$ on $x\ge2$ still contains
an $O_i$. By anticommutation it is killed by (2) when its
primitive has $R=17$.

Explicitly suppose a source $S$ at degree twenty-seven has
$R\le18$ and is closed under $d_S$ in the specified range.
The following are sufficient tests in full grades.

1. At $R=18$ there is no term at $x=l=0$ and no term with
   $x=1$ in the $O_i$ basis. Closure gives $D S_{18}=0$.
   Put $V_{17}=H S_{18}$. Then $D V_{17}=S_{18}$ and
   $\pi_{11}B V_{17}=0$.
2. In $S-d_S V_{17}$, the term $P_{17}$ at $R=17$ is
   $D$-closed. If its component $x=l=0$ is zero, put
   $V_{16}=H P_{17}$. Then $D V_{16}=P_{17}$ and the bound
   on $R$ alone kills its contact. The remainder has $R\le16$
   and the [deficit primitive](spin-deficit.md) applies.

The first test holds for any $S_{18}$ with $l=1$ and only
first-jet singleton paths. Indeed the change to $O_i$ does
not act in order one. The number $x$ is even in this sector,
and a closed term at $x=0$ of positive order must be zero by
(1). At this first test the $f\ge7$ quotient makes no difference:
there are at most four paths by the five-direction exterior
bound and parity, so $D$ has $m\le5$. Likewise the second test
is automatic if all paths of $P_{17}$ are first-jet singletons
and $l=0$. With the cutoff keep (1) in full when applying $H$,
or first verify that the $D$-closure is unchanged by the cutoff.

For an inhomogeneous equation $d_S K_2+S+A=0$ the closure in
the first test is $D S_{18}=-(d_S A)_{19}$, and for the
second it is $D P_{17}=-(d_S A)_{18}$. The equalities use
the stated upper bound on $S$. The test requires the indicated
right sides to vanish or their contributions to be retained
as sources. In particular there is no automatic assertion on
the constant term $x=l=0$ after subtracting the full
$d_S V_{17}$.

Run `python3 -IB spin-centered.py | cmp - spin-centered.log`
for rational simplex moments, the odd translation coefficients
and the conjugated homotopy.
