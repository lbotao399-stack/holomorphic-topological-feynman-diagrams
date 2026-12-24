# The four-transverse term at weight seventy-four

Use the [degree-thirteen layers](../plane-thirteen-74/) with $C_m$ the Cartan-relative layer having $m$ transverse arguments. For the first transverse differential $d_1$,
$$
 \dim\frac{\ker\big(H^{13}(C_4)_{74}\xrightarrow{d_1} H^{14}(C_5)_{74}\big)}
 {\operatorname{im}\big(H^{12}(C_3)_{74}\xrightarrow{d_1} H^{13}(C_4)_{74}\big)}
 \le139-16-23=100 .
$$
This bounds the four-transverse contribution. The five- and six-transverse terms remain open.

## Two singletons

At three positions the four labels form a pair and two singletons. Use the pair as translation center. The two singleton variables enter symmetrically in the [polynomial image](../plane-witt-blocks.md#images-with-at-least-two-positions). On the Čech row their transposition exchanges two degree-one factors, giving an extra minus sign. Equivalently the invariant polynomial factors have basis in the two elementary symmetric functions, whose residue Jacobian is the difference of the two positions. Hence the required all-negative summand, and likewise its dual polynomial summand, is alternating in the two singletons. The tail variables remain separately alternating.

In the [rank calculation](four.py) retain increasing exponents on the two singletons, use a minus sign for exchange and drop equal exponents. With $s$ tails, positive Witt degree $q_0$ and parameter $D$ the [ranks](four.log) are
$$
\begin{array}{ccc|rrr|r}
s&q_0&D&\dim&\text{in}&\text{out}&\text{bound}\\\hline
3&2&25&996&148&826&22\\
5&0&17&46&43&0&3
\end{array}
$$
The other three-position terms already vanish in the ordered calculation. Replacing $47,5$ by $22,3$ gives $28,49,55,7$ at $s=3,4,5,6$ and total bound 139.

## Outgoing map

Use [one marked quadratic argument](../plane-witt-mark.md) and the [two-position exchange formula](../plane-witt-pair.md). At $s=5$ and two positions the unmarked degree is $q_0=1$. Marking gives positive degree zero, six tails and parameter $D-3$. For two pairs the moment degrees are positive even numbers summing to 42. The smaller takes each value $2,4,\ldots,20$, with no equal pair. The marked gain is one in each of these ten systems. For a triple with one singleton the internal order zero term has no gain, whereas order one gives one on each of its six copies.

A preceding marked cochain in total degree thirteen with $s'\ge6$ tails and $b$ unmarked positions has positive Witt degree $7-b-s'$. At $s'>6$ there are no slots. At $s'=6$ this is negative for $b\ge2$. A smaller active degree cannot supply an incoming differential to active degree two after taking active cohomology first. This is the [filtration test](../plane-witt-pair.md#detection-and-ranks). Thus the outgoing rank is at least $10+6=16$.

## Incoming map

At $m=3$, take the terms in degree twelve with at least five tails. All degree-eleven terms at those tail counts vanish by the preceding ranks. Degree thirteen is zero on all these pieces and on all lower tail counts by the [layer calculation](../plane-thirteen-74/). The following entries therefore lift independently. The dimensions $N_i$ are those after contracting the positive Witt bracket.
$$
\begin{array}{ccc|c|rrrr|rrr}
 b&s&q_0&D&N_0&N_1&N_2&N_3&\dim H^{q_0}&\text{gain}&\text{copies}\\\hline
1&5&2&25&84&127&48&4&1&1&7\\
1&5&2&26&101&154&60&6&1&1&6\\
1&6&1&22&14&18&3&0&1&0&7\\
1&6&1&23&20&25&4&0&1&1&7\\
2&5&1&24&324&451&125&4&6&3&1
\end{array}
$$
The [replay](four.log) checks vanishing in all other positive Witt degrees in each system. Degree four has no slots since $D-\binom s2<22$. Hence the indicated dimensions follow over the rationals by Euler characteristic. The preceding marked degree twelve vanishes at every tail count at least six. The first transverse differential consequently has rank at least $7+6+7+3=23$ on these sources.

In both directions the calculation uses the [modular cycle selector](../plane-witt-64-68/check.py) with the positive Witt bracket checked at 251 through weight 27 and degrees zero through five. The coefficient bounds require no larger bracket weight. Each selected marked cycle and its image have their full Chevalley–Eilenberg boundary checked, before projecting the image modulo incoming boundaries. The preceding marked vanishing makes the reduced cone cohomology an upper bound on the rational kernel by the [integer cone comparison](../plane-witt-pair.md#detection-and-ranks). For the incoming calculation the source dimensions are exact, so this gives the stated lower rank. Finally $d_1^2=0$.

Run in this directory with Python and a C++20 compiler.
~~~sh
python3 -IB four.py | cmp - four.log
~~~
