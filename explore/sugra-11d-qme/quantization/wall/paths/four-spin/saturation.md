# One two-form on the genuine open first-jet quotient

Take four positive spinors at determinant nine with no vector arguments. Separate one closed two-form $D$ with $d\ge0$ further derivatives. Use sixteen positive skew first jets on the other factors and set ordinary closed traces on those jets to zero. On the **actual first-jet quotient** there is no alternating relative spinor symbol, for every $d$. This is a statement on the degree-zero presentation modulo its first relations. Higher resolution homology and additional ordinary traces require separate tests.

Let $E$ be the five-dimensional space of spatial derivatives. The mark is of type $(d+1,1)$ by closedness and occurs in $E\otimes\operatorname{Sym}^{d+1}E$. There are three relative momentum strips. Before adding those three and the strip of size $d+1$, the first spatial row must reach nine. The open first-jet partition $\lambda$ therefore has $\lambda_1\ge8$.

## The first cap

Use the [two-species metric presentation](top.md#the-two-direction-quotient), with its simultaneous reflection and both orthogonal branches. In the first-jet quotient the bracket of any two spatially labelled skew jets vanishes. The open columns of lengths one through five are exterior in spatial directions, symmetric in their two species labels at odd length and alternating at even length. A primitive with $p$ paths has first row at most $p\le8$. Thus $p=8$, $\lambda_1=8$ and the first rotation has spin zero.

At this $p$ the [cap exponent](finite.md#the-cap-on-the-first-relation) is $17-2p=1$. Denote by $P_k$ the polynomial multiplicity on $k$ open columns, at sixteen spatial entries. It suffices to use
$$
                              P_8/C P_9.
$$
Indeed the cap on the relation can close a column or join two. Every closure is set to zero and every term with a pre-existing ordinary trace remains zero. No additional relation can enlarge this quotient. The species spin bound on the source is automatic on each summand mapping to the target, since eight target columns have spin at most eight.

At first-direction weight eight every column in $P_8$ contains direction one. In $P_9$ exactly one column omits it. A contributing joining must use this column. In [the exact calculation](saturation.py) transpose the joining. For each distinct output word $z$ split it as $x,y$ with direction one in $x$ alone. Orient each word in both orders on the ends, with reversal sign $(-1)^{L+1}$ at length $L$. Contract the two adjacent ends by the alternating tensor. Sort the remaining ends with the same reversal rule, and the spatial directions by exterior sign. The exterior word signs are the signs of sorting $x,y$ followed by the remaining words on the input and $z$ followed by the remaining words on the output. Multiply by the number of occurrences of $x$ on the input. The word $y$ occurs once. These are the entries on monomials of the transposed cap.

The [rational ranks](saturation.log) give the following cokernel dimensions at nonnegative species weights. The weights are integers with the singleton species of weights $1,0,-1$.
$$
\begin{array}{c|rrrr}
 \text{spatial weight}&0&1&2&3\\ \hline
 (8,2,2,2,2)&5&5&1&1\\
 (8,3,2,2,1)&1&1&0&0
\end{array}
$$
Higher weights are absent. Species spin multiplicity is the difference of successive weight dimensions. At a fixed first row eight, every transverse partition of size eight contains the balanced weight $(2,2,2,2)$. Every such partition except $(2,2,2,2)$ also contains $(3,2,2,1)$, by dominance. Hence only species spins one and three are possible. Spin three has only
$$
                         \lambda=(8,2,2,2,2).
$$

## Alternation

The rotation action on the four Clifford axes can be fixed without a character ambiguity. For a quarter-turn of two axes, the lift is the product over sixteen orthogonal directions of the Clifford quarter-turns on the two copies. The normalized trace of each factor is $\cos(\pi/4)$, and the trace of every nonempty product of distinct bivectors is zero. Thus the trace of the lift on four Dirac factors is
$$
                     256^4\cos(\pi/4)^{16}=256^3 .
$$
The graded exchange of the two factors followed by chirality on the flipped axis implements the same orthogonal change. Its trace on the pair is $128+128=256$, and on all four factors it is $256^3$. By Clifford irreducibility the two lifts agree. The same computation works for the opposite quarter-turn. On four positive spinors the exchange acts by ordinary permutation. On four negative spinors the two minus signs cancel.

Even sign flips of the axes therefore act trivially on the simultaneous chiral extension. On either rotation three-space the flips give the diagonal sign changes of determinant one in the basis of complementary coordinate pairs. There is no fixed vector in spin one. In spin three, realized as harmonic cubics in coordinates $x,y,z$, the fixed space consists of $xyz$. A quarter-turn acts on these three coordinates by a signed transposition of determinant one, hence acts on $xyz$ by minus one.

For the remaining $\lambda$ the spatial complement is $(7,7,7,7,1)$. After removing three momentum strips the mark $(d+1,1)$ must have $7\le d+1\le7$. Thus $d=6$. The three momenta have total degree $27-6=21$ and type $(7,7,7)$, since their partition has width at most seven and at most three rows. In the leading relative symbol the four momenta sum to zero. Their permutation representation on the three independent directions has determinant the sign, so the seventh determinant power also gives the sign. The only possible spinor line already has the sign. Their product is symmetric and its alternating projection is zero.

Run
~~~sh
python3 -IB saturation.py | cmp - saturation.log
~~~
