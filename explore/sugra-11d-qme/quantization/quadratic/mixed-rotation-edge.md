# The remaining Hessian class has a common primitive

Take the [globally represented ordinary input](mixed-rotation-translation.md), with exactly three higher factors in its leading noncube term, weight $55$ and output degree $20$. Assume that the leading class comes from the following source of the rotation connecting map:
$$
 \begin{array}{c|l}
 \gamma^{-u} & \text{allowed passive factors}\\\hline
 u=3 & (fh)^{-1},\ (f^2h)^{-1},\ (fh^2)^{-1}\\
 u\ge4 & (fh)^{-1}.
 \end{array}
$$
Its image **vanishes in the joint output at rotation poles two and one**. The result applies to the ordinary contribution $\partial_0u_{11}$ with the stated hypotheses. Deeper passive poles, lower higher-factor terms, the next graded pieces and the varied inputs of the [full equation](mixed-four.md) remain separate.

## The one-dimensional kernel

The [translation test](mixed-rotation-translation.md#joint-ranks) bounds the joint kernel of the support trace in the source and the $157$ translation coefficients by one dimension. There is an exact nonzero vector in this kernel. We describe it by rational elimination in three profiles, all with $u=3$. Write $r,s$ for the pole orders of $f,h$. Use the overlap row ordering of the [common primitive](mixed-rotation-joint.md#detecting-the-source-classes), with fifteen $J$ powers per word.
$$
 \begin{array}{cc|c|r|l}
 r&s& \text{degrees}&\text{ordinary pivots}&\text{extra rows}\\\hline
 1&2&(4,4,19)&61&345,\ 360,\ 375,\ 435\\
 1&1&(4,4,20)&79&\\
 1&1&(4,5,19)&148&
 \end{array}
$$
On the first triple subtract ordinary pivots from each extra row. On the last two triples subtract their pivots from the induced terms. Carry the same changes to the raw coefficient at $f^{-1}\alpha^{-1}\beta^{-1}I^{-1}J^{-1}$, before quotienting by the translation. In these four rows impose zero residual on all support columns. Allow only the following raw coefficient, with $D_0Y_{n,i}=(i+1)Y_{n+1,i+1}$:
$$
 D_0\big(Y_{4,3}^2Y_{19,13}\big)
   =14Y_{4,3}^2Y_{20,14}+8Y_{4,3}Y_{5,4}Y_{19,13}
$$
times a scalar. The [calculation](mixed-rotation-edge.py) gives rank three on these four rows over the rationals. Normalize the solution by setting the distinguished coefficient on word $(0,1,4)$ of $(4,4,19)$ to one, suppressing the common factor $27^{-8}$ in that coordinate. The raw multiple is nonzero. This proves that the vector spans the kernel. It need not be realized by a global cochain for the conclusion about the image.

## Hessian, linear term and rotation together

Use the [passive change](mixed-trace-pair.md#the-whole-passive-transformation) and the [rotation lift](mixed-rotation-joint.md#mixed-lifts-of-the-binary-rows). For a single kernel row of degree $n$ and normalized weight $v$ take the coefficient $x_{a,b,g}$ of $\bar h^a\bar f^b\gamma^g$ in its lift. It acts in degree $n+a+2b+3g$ with weight $v-2a-2g$. The orders needed are
$$
  g=0,\quad a+2b\le3,
   \qquad\text{or}\qquad
  g\in\{1,2\},\quad b=0,\quad a\le1 .
$$
In the [binary recursion](mixed-anchor.md#normalization-and-the-binary-anchor) at $z^j$ the three extra terms are
$$
  2y\partial_t W_j^{(a-1,b,g)}
    -\partial_y W_j^{(a,b-1,g)}
    +(j+1)W_{j+1}^{(a,b,g-1)}.
$$
Negative indices give zero. Use the deformed potential also in the Hamiltonian and the vertical columns. Solve the coefficient equation for annihilating these columns in increasing $a+2b+3g$, keeping distinct triples with the same increase. The pure Hessian first variation and the full $a=0$ recursion agree with the previous calculations.

For clarity write $\Phi(m,x)_i$ for the coefficient on the original $y^it^{m-i}$ after the homogeneous substitution in the [overlap rows](mixed-trace.md#rows-from-the-overlap), at $I=1$. Put $d=(c^2-1)/3$, $\Delta=(c^2-4)/3$. After the full substitution, the coefficient of $h^Af^B\gamma^G$ on the original $y^it^{M-i}$ with $M=n+A+2B+3G$ is
$$
 \sum_{\substack{a+2k+t=A\\ a,k,t\ge0}}
   \left(-\frac d2\right)^a
   \frac{\binom{B+k}{k}}{4^k d^{B+k}}
   \sum_{\substack{0\le j\le t\\j\le i,\ t-j\le M-i}}
     \binom ij\binom{M-i}{t-j}
       \left(\frac c2\right)^j\left(-\frac12\right)^{t-j}
       \Phi(M-t,x_{a,B+k,G})_{i-j}.
$$
Here $k$ counts the quadratic shifts in $(f+h^2/4)/d$, and $t$ counts the displacements of the two original arguments. The coefficient becomes polynomial after multiplication by $d^{B+\lfloor A/2\rfloor}$. Clear rational denominators with a common scale for every component of a given lifted row in a profile.

Use the following prefactors before clearing:
$$
 \begin{array}{c|rrrrrr}
 (r,s)&(1,1)&(1,2)&(1,3)&(1,4)&(2,2)&(2,1)\\\hline
 p&0&1&2&1&2&1\\
 q&7&8&9&9&8&7
 \end{array}
 \qquad d^p\Delta^q,\qquad p-2q=r-s-14 .
$$
In the product of three factors the term of order $j$ from the pole expansion has coefficient $\binom{r+j-1}{j}(-1/4)^j$. Sum over all assignments with
$$
 r'=r+j-\sum_i B_i,\qquad s'=s-2j-\sum_i A_i,\qquad
 u'=u-\sum_i G_i,\qquad r',s',u'\ge1 .
$$
The sums are over the three lifted factors. The remaining $d$ exponent $p-\sum_i(B_i+\lfloor A_i/2\rfloor)$ is nonnegative for every assignment in these profiles. The support weight increases by $2(j+\sum_i(A_i+B_i+G_i))$. This compensates the total loss, including the pole expansion. Thus the trace at $I=1$ keeps the same denominator choice at every order. In the integer calculation multiply all components by $4\cdot3^{12}$ and suppress the common $3^{-j'}$ for a target column with $d^{j'}$. All other factors of three are retained.

## Lower poles

At rotation poles two and one take the following extra profiles and all their targets under the preceding assignments, including the targets of the original three source profiles.
$$
\begin{array}{ccc|l}
 u&r&s&\text{degrees}\\\hline
 2&1&2&(5,6,19)\\
 1&1&3&(4,5,23),\ (5,6,21)\\
 1&1&4&(4,8,19),\ (5,7,19),\ (6,6,19)\\
 1&2&2&(4,6,21)
\end{array}
$$
There are $74$ profiles including the three sources. Process them by decreasing $u$, then decreasing $r+s$. Every nonidentity assignment decreases one of these two numbers without increasing the earlier one. At each step subtract the ordinary pivots and retain the changes on all later profiles. Supply free corrections by the [negative Laurent coordinates](mixed-rotation-translation.md#joint-ranks) whenever a profile has outgoing terms. Use the [same elimination](mixed-rotation-joint.md#keeping-the-same-double-pole-primitive) on the residual columns. In particular all changes at rotation pole two contribute their induced terms at pole one.

The [replay](mixed-rotation-edge.log) starts with $21$ nonzero lower profiles. The following counts give the ordinary profiles and the free rows added and used as pivots.
$$
 \begin{array}{ccc|r|r|r}
 u&r&s&\text{profiles}&\text{added}&\text{eliminated}\\\hline
 2&1&2&3&7&0\\
 2&1&1&7&5&0\\
 1&1&4&3&55&0\\
 1&1&3&8&70&10\\
 1&2&2&4&58&5\\
 1&1&2&16&43&75\\
 1&2&1&10&92&0\\
 1&1&1&20&0&35
 \end{array}
$$
The final residual is zero on every column over the rationals. Modular pivots select minors only. Thus the possible source line, and hence every global input subject to the stated restrictions, maps to zero at the two output poles together.

Run with Python FLINT via `python3 -IB mixed-rotation-edge.py | cmp - mixed-rotation-edge.log`.
