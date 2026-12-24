# The constant-slot condition depends on the primitive

Use the [six solved equations](../odd/through-eleven.md), the
[coefficient convention](ward-two.md) for $I_s$ and
$Q=d_0+d_2$ at unit coupling. Already among exact changes fixing
the first five equations there exist
$$
 I_{11}\Delta Y_{11}\ne0,\qquad
 I_{12}d_2\Delta Y_{11}\ne0 .                                  \tag{1}
$$
These are the maximal possible counts. Indeed $d_2$ replaces
a differentiated vector, so at most one new constant slot can
occur. The change below is relative to the linear fields as well.

Use the fixed volume $\Omega$ and let brackets on a five-form
denote its coefficient relative to $\Omega$. In the symbol of a
generator $Z$ take five ordered vector inputs with momenta
$p_1,\ldots,p_5$ and amplitudes $X_1,\ldots,X_5$, and eleven field
strengths, displayed diagonally as $F$. The five vector factors
occur in the displayed order, with $X_6=X_1$ only in this cyclic
product. Take the integrated symbol
$$
 [p_1\wedge\cdots\wedge p_5]\,
 [p_1\wedge p_2\wedge p_3\wedge F]^{11}
 \prod_{\substack{1\le i\le5\\\text{cyclic order}}}p_i(X_{i+1}).
$$
Use the exterior coefficient on vector tests, equivalently the signed
sum over all assignments of labels to the five ordered slots. Its jet
degree is $5+33+5=43$ and its principal weight is
$2\cdot43-2\cdot5-11=65$. All vector orders are at least two.
The generator has length sixteen and eleven forms. Its change
$\Delta Y=QZ$ starts with $\Delta Y_{11}=d_0 Z$ and
$\Delta Y_{13}=d_2 Z$. In particular $d_0\Delta Y_{11}=0$.
It preserves the six equations and changes the next right side
by a $d_0$ boundary, since $d_2d_0Z=-d_0d_2Z$.

Use the coordinate covectors $dx^i$ for $i=1,\ldots,5$ in volume
order. Take $p_i=dx^i$ and $p_6$ minus their sum. The six vector
tests, in order down the rows in these same coordinates, are
$$
 \begin{pmatrix}
 0&1&-1&0&-1\\
 1&0&1&-1&0\\
 2&-1&0&1&0\\
 -1&1&0&0&2\\
 0&-1&1&-1&0\\
 0&-1&0&2&-1
 \end{pmatrix},\qquad
 f=dx^1\wedge dx^2+dx^3\wedge dx^4 .
$$
They obey $p_i(X_i)=0$ separately. For $I_{11}d_0Z$ all
field strengths are constant. Replacing a vector by a bracket
leaves five vector momenta summing to zero so their determinant
vanishes. Replace one of the eleven forms instead by
$-p_r\wedge\iota_{X_r}f$ with the remaining vector label $r$.
The exterior sign for placing this label last, multiplied by
the determinant of the other five momenta in their order,
equals one. Commuting the odd differential past the five vector
slots contributes a minus sign. Thus the six contributions in
order of $r$ add to
$$
                   -44+55+77+33-110+33=44 .
$$
For $I_{12}d_2d_0Z$ use just the first five vector tests and the
field strength $p_6\wedge(dx^1-2dx^3)$. Its product with $f$
is $\iota_{X_6}\Omega$. The factor $1/2$ of $d_2X$ cancels
the two choices for the nonconstant input. Two constants on
the inserted vector give zero by differentiation. Inserting the
sixth vector first has exterior sign $(-1)^5$, giving $-44$.
This proves (1).

Run `python3 -IB highest.py | cmp - highest.log` here. Thus an
automatic bound on arbitrary partial solutions cannot provide the
hypothesis of the [three-constant argument](ward-three.md).
Whether a representative with this bound exists remains a
separate question.
