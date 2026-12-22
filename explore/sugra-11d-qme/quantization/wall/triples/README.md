# Three brackets on the three rows of length five

For free Lie $L$ put $M_{(5,5,5)}=(S_{(5,5,5)}L)_L$. At eighteen letters its formal projection to the product of cyclic degrees $(6,4,4)$ is injective in every ordinary type of height at most eight. The [action computation](../action/README.md) and the [character check](check.py) give 324 copies on 90 types. The [fixed tests](columns.txt) attain all 324 pivots.

Use the [initial projection at fifteen letters](../seventeen/README.md#two-brackets-on-555). At that stage the six-block contains one bracket and one marked singleton from a distinguished alternating triple. The other four triples have one entry in each block, with the four entries in each block symmetric. This projection is nonzero and unique up to scale. Take it in the formal cyclic decomposition **before** applying the following functionals.

## Transpose of the substitutions

Write $r=(6,4,4)$. Take block lengths $r_i+f_i$ with $f_1\ge1$, $f_2\ge f_3\ge0$, and $\sum_i f_i=4$. In a block with $f_i>0$ fix the first $f_i+2$ entries in cyclic order. For $(8,5,5)$ retain one more such entry in the first block. The remaining entries are passive. If $f_i=0$ all entries are passive. Sum over the insertions of the passive entries, treating them as commuting scalars. This is a cyclic functional, with reversal sign $(-1)^{f_i}$. Symmetrize the two four-block factors.

As in the [tetrahedron test](../old18/README.md#the-spin-tests), transpose three successive bracket substitutions. At each step sum over adjacent oriented pairs in the active cycles, replacing the pair by a skew label for that step. A bracket involving a passive entry gives zero. The insertion sum on the other entries becomes the insertion sum on the shorter cycle. Stop the first active cycle at three entries, or four on $(8,5,5)$, and the others at two. Indeed the initial lengths $7,4,4$ require exactly $f_1-1,f_2,f_3$ merges respectively.

## The marked singleton

Here is the factor for a passive marked singleton in the first block. After the substitutions have been removed, let $n=3$ or $4$ be its active length and let $u_i$ be the corresponding three-coordinate vectors, in cyclic order. By polarization take the four symmetric remaining arguments in that block against the fourth power of one linear form $\ell$. Write
$$
\begin{aligned}
 A_n&=\sum_i\sum_{j\ne i,i+1}\det(u_i,u_{i+1},u_j)
                   \prod_{k\ne i,i+1,j}\ell(u_k),\\
 B_n(v)&=\sum_i\det(u_i,u_{i+1},v)\prod_{k\ne i,i+1}\ell(u_k).
\end{aligned}
$$
The distinguished pair is adjacent among active entries. The marked singleton is active in $A_n$ and is the passive entry $v$ in $B_n$. Expanding $\det(a,b,c)\ell(v)$ by putting $v$ in turn in each of the three slots gives
$$
                 A_n\ell(v)=nB_n(v).
$$
Indeed replacement in the last slot contributes $(n-2)B_n(v)$. In either other slot the sum over all ordered pairs of the two surviving vectors vanishes by alternation. Removing the omitted adjacent pair gives $B_n(v)$ in each case. Consequently the sum over all $7-n$ passive choices and all active choices is $7/n$ times the active contribution. The factor is common to every evaluation of that column. For $n=3$, $A_3=3\det(u_1,u_2,u_3)$. For $n=4$ keep all eight terms. This argument also excludes fewer than three active entries, since the two possible adjacent orders at length two cancel.

For the four remaining triples use the coefficients of $\det(X,Y,Z)^4$ in three groups of variables, multiplying by the factorials of the coordinate multiplicities within each group. This is the polarization on the four symmetric entries of each block up to common row factorials. The last two blocks can be exchanged since the fourth power is even.

## Replay

In each record the shape and multiplicity precede the columns. Each column gives the three values $f_i$, a slash and the zero-based permutation of eighteen positions down consecutive Young columns in base 36. Alternate the row labels in each Young column. For positions in one active triangle and in the same Young column, sorting the assigned labels omits a common factorial because the triangle is alternating. Unmerged labels one through three are coordinate vectors. Other unmerged labels are zero. At each transpose step assign a fresh label to an ordered pair, changing sign on reversal. Separate exterior squares at the three steps are allowed. Equivalently, on each enlarged alphabet substitute a fresh label by the corresponding bracket times a parameter for that step. Taking the coefficient linear in each parameter gives precisely the successive substitutions above. The [program](replay.cpp) uses fixed integer values on these labels and tests all columns modulo $1009$. Run `bash replay.sh | cmp - replay.log` with Python 3 and C++17 to verify the [ranks](replay.log).
