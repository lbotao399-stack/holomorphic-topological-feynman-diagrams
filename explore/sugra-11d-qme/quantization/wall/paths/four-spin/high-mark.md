# Three fourth traces and the mixed quintuple at eight and seven vectors

Use the [free six-vector equation](six-free.md) after the
[lower removals](mark-removal.md). Write $F=\partial A$,
$Q=[\Psi,\Psi]/2$, and $C_4,B_j,E_j$ for the symmetrized traces
with zero, one and two entries $Q$ in the
[bracket variation](mark-removal.md#take-the-bracket-variation-first).
The remaining entries are $F$, four on $C_4$ and $j$ on each
of $B_j,E_j$. In the following table each row can be removed
by one common boundary, with arbitrarily differentiated whole
factors. Here $s$ counts the old metric currents $D$.
$$
\begin{array}{c|c|c|l}
 s&P_8&Z'_7&C'(6)\\\hline
 1&C_4^3&B_3 C_4^2&E_2 C_4^2,\quad B_3 B_3 C_4\\
 2&0&B_5 C_4&E_4 C_4,\quad B_5 B_3\\
 0&0&B_5 C_4^2&E_4 C_4^2,\quad B_5 B_3 C_4
\end{array}                                                       \tag{1}
$$

## Quotients by the explicit variation

The equations are $d_X Z'_7=-\delta P_8$ and
$d_X C'(6)=-\delta Z'_7$ on free coefficients. For the first
row use [the four pieces](mark-removal.md#two-through-four-fourth-traces)
at $r=3$. For the second use [the mixed quotient](mark-removal.md#quintuple-and-fourth-trace).
For the third, label the two copies of $C_4$. The projection of
the variation of $B_5 C_4^2$ onto the two product terms is
injective, since at either varied $C_4$ it uses the injection
$S_4\to P_{\rm mom}\otimes\Lambda^3 L$ of closed four-form
symbols into free three-form symbols. Thus the $E_4$ term
embeds in the quotient. In the two remaining products take
the three-form slot modulo $S_4$ to obtain $S_3$. At zero
such quotient slots, divide the two copies by their diagonal.
This gives the following pieces, with $L$ the space of first
derivatives and $P_{\rm mom}$ the one-slot momentum ring.
$$
\begin{aligned}
 &(P_{\rm mom}\otimes\Lambda^4 L)\otimes S_4^{\otimes2},\\
 &2\text{ copies of }(P_{\rm mom}\otimes\Lambda^5 L)\otimes S_3\otimes S_4,\\
 &(P_{\rm mom}\otimes\Lambda^5 L)\otimes S_4^{\otimes2}.
\end{aligned}
$$
Here $S_j$ denotes a closed $j$-form including all jets.

It suffices to show that transport cohomology in vector degree
six vanishes on each piece. As in the [lower test](mark-removal.md#vector-cohomology-at-four),
eliminate one free momentum by parts. If there is none, apply
the gradient sequences first on the smallest nonmetric form
degree. This gives the following point tests at six, writing
$p$ for the undifferentiated exterior rank and listing the
remaining nonmetric closed forms.
$$
\begin{array}{c|l}
 s& (\text{remaining slots},p)\\\hline
 1&(S_4 S_4,2),\ (S_4 S_4,3),\ (S_3 S_4,2)\\
 2&(S_4,4),\ (S_3,5)\\
 0&(S_4 S_4,4),\ (S_3 S_4,5),\ (S_4 S_4,5)
\end{array}                                                        \tag{2}
$$
Only the first row also needs lower point tests. These have
the same or fewer slots and a single exterior test. The sum
of the nonmetric form degrees before starting the sequences
is at least $3+3+4=10>6$, so no integrated remainder persists.

## Passive bounds

Let $\mu$ be a polynomial spatial type of the point coefficient,
$\lambda=(9-\mu_5,\ldots,9-\mu_1)$ its complementary vector
weight. Each closed $j$-form contributes a potential column of
height $j-1$ and one horizontal strip. In the first two rows of
(2) there are three strips. Before adding them there are at
most four exterior columns, of which at least one has height
one. Interlacing gives
$$
                 \mu_4\le4,\qquad \mu_4+\mu_5\le7 .
$$
The same inequalities hold for the lower point tests. Thus
$\lambda_2\ge5$ and $\lambda_1+\lambda_2\ge11$. This excludes
every quadratic row through five strict fields since it has at
most ten positive boxes. It excludes [the two higher rows at
five](fifth.log) as all their $\lambda_2$ are below five. The
[lower passive calculation](passive.md) handles smaller degrees
and the [six-vector test](../spin-ten/upper/#six-vectors)
excludes every excess above six at degree six. Positive linear
cohomology leaves at most three strict fields. In the last row
of (2) only two horizontal strips and three columns are available.
Thus $\mu_3\le3$ and $\lambda_3\ge6$, which also excludes
the quadratic row at six.

## The active two-form

For the first two rows of (2), distinguish one $D$ and freeze
the orders of all other forms. On this associated graded the
nonlinear vector action remains on the distinguished slot alone.
The passive tensor now has two strips and three columns, so its
complementary weight $\tau$ satisfies
$$
                       \tau_1\le9,\qquad \tau_3\ge6.
$$
With $K_i^*$ the quadratic bracket quotient and
$T_m=\ker(\operatorname{Sym}^m L\otimes L\to\operatorname{Sym}^{m+1}L)$
the active two-form at momentum degree $m$, the only necessary
outgoing test is
$$
                   K_6^*\otimes T_m\longrightarrow
                   K_7^*\otimes T_{m-1},\qquad m=|\tau|-7 .
$$
The [calculation](high-mark.py) tests every weight in the displayed
bounds. A type $\nu$ of $K_6^*$ permits $m\le9-\nu_5$ by
horizontal interlacing. A contributing type of $K_7^*$ has
second row at least $\tau_3-1\ge5$ by removing one box and
a horizontal strip. Thus the
[rational quadratic products](../spin-ten/upper/#marking-a-vector)
already cover the calculation. The [two-form action](../../../odd/sextic/#the-quadratic-action)
is tested on all 77 weights. Both [rank replays](high-mark.log)
give the same middle dimensions and outgoing ranks.
$$
\begin{array}{c|rrrrrrrrr|r}
 m&5&6&7&8&9&10&11&12&13&\text{total}\\\hline
 \dim&1&8&24&43&56&51&32&13&2&230\\
 \operatorname{rank}&1&8&24&43&56&51&32&13&2&230
\end{array}
$$
The rational products reduce to the tested ones at $1009$
and the Pieri denominators are units. The rank lower bound
therefore proves injectivity in characteristic zero. Filtering
first by the orders of the frozen slots and then by vector
excess proves vanishing at degree six. Average back over the
labels.

Apply the [common primitive](mark-removal.md#a-common-primitive)
at vector counts raised by two. The three inputs of that primitive
have respectively seven, six and five vectors, in spin degrees
zero, two and four. Keep the entire differential in higher spin
degrees and the [three induced changes](../../twelve.md#the-actual-identity-and-simultaneous-changes).
No earlier pure, two-spinor or four-spinor row is reintroduced.
On six spinors the possible new term at five vectors is part of
the homogeneous equation through five.

The remaining lower inputs in this choice are
$$
\begin{array}{c|c|c|l}
 s&P_8&Z'_7&C'(6)\\\hline
 5&C_4&B_3&E_2\\
 4&0&B_5&E_4\\
 3&C_4^2&B_3 C_4&E_2 C_4,\quad B_3 B_3
\end{array}
$$
No vanishing for these three rows follows from the active test.

~~~sh
python3 -IB high-mark.py --prime 1009 | cmp - high-mark.log
python3 -IB high-mark.py --prime 1013 | cmp - high-mark.log
~~~
