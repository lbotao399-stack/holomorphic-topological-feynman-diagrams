# Independent check of the direct-current reduction

I reviewed [the reduction and its proof](../../explore/circuit-general/source-support/words.md)
on the free current ring. A conductance derivative on a slot
$Y_{fa}$ contributes $\mathbf1_{f=i}Y_{fa}-Y_{fi}Y_{ia}$,
including when $a$ is a free source direction. Thus the diagonal
multiplier from the quadratic part counts the union of one row
and one column, subtracting the intersection once. The signed
volume supplies $H-(n+H)x_i$. Crossings create no new direct
slot for any of the marked dipoles.

Expanding the two quadratic derivations on one generator gives
the two symmetric cubic terms and the two exchanged row terms
of the manuscript. The volume commutator cancels because each
derivative on the other direct slot gives $-Y_{ij}Y_{ji}$.
In the ambiguity for $x_ix_j F$ the two remaining right-hand
operators act on words with at most the original number of direct
slots in $F$. Their outputs therefore have strictly smaller direct
multiplicity than the ambiguous word. This justifies induction
without multiplying a previously integrated identity. Every
element of the span of the rescaling identities reduces to zero.
Since the reduction fixes direct-free words, their vector-space
count through degree $D$ is the claimed binomial coefficient.

For the simultaneous elimination of $m$ copies I checked the
two terms of the recurrence divided by the proposed coefficient.
Their numerators over $m$ are $(m-j)(p+m+j-1)$ and $j(p+j-1)$.
The sum gives $p+m-1$. Factoring out the shifted beta-moment
coefficient leaves $(-1)^j j!/(p+j-1)_j$, as needed for the
monic Jacobi statement. The beta parameters are positive since
$p-u=n+c_i$.

The [code](../../explore/circuit-general/source-support/words.py)
weights each bounded multiplicity pattern by the product of its
binomial choices. The independent physical test uses the
simplex moments at one loop, followed by the signed old-current
factor $(-1)^{n-1}r_*$ and the two beta integrations. I reran
the comparison from the project root.

~~~sh
cd explore/circuit-general/source-support
python3 -B check_words.py | cmp - check_words.json
~~~

All 18,838 formal words and 8,680 physical tests reproduce the
receipt, including the 8,405 words using an exterior row.
