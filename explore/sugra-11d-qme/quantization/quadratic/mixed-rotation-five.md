# Five rotation classes and their passive primitives

In the [noncube calculation](mixed-four.md) keep weight $55$, degree $20$ and exactly three higher factors. Quotient out rotation pole one. From arbitrary rotation poles $u\ge3$ with passive factor $1/(fh)$, the connecting map to pole two has **rank five** with the same passive factor on the target. Its composite with the inclusion allowing $1/(f^r h)$ for $1\le r\le3$ on the target is **zero**. Thus the rotation term from this source can be removed before testing the [66 coordinates](mixed-trace-three.md) at pole two.

This leaves open deeper passive sources, terms induced from fewer higher factors, the two varied differentials and the output at pole one, including the changes induced by these primitives.

## The five images

Write $A_{uv}$ for the [lifted trace](mixed-rotation-source.md#the-simultaneous-rank) of order $u-v$ from rotation pole $u$ to $v$. The [source bound](mixed-rotation-source.md) and the [first transition](mixed-rotation.md) give the upper rank five. For each of the five profiles at pole four choose a row of $A_{44}$ and subtract ordinary pivot rows to obtain a combination $a$. Solve at every reachable profile of pole three for rows $b$ such that
$$
  a A_{44}=0,\qquad a A_{43}+b A_{33}=0 .
$$
The overlap class therefore lifts through pole three. Its image at pole two is represented by
$$
                         z=a A_{42}+b A_{32}.
$$
The [calculation](mixed-rotation-five.py) clears one common denominator and divides the whole image by its integer content. The chosen row indices start at zero. For each ordered word of kernel indices in the [trace basis](mixed-rotation.py), sorted within repeated degrees, there are fifteen consecutive $J$ coefficients of the prescribed parity at $I=1$.

For a target triple $t$ let $B_t$ be its ordinary trace and $K_t$ a matrix with columns a basis of its right kernel. The calculation takes the kernel on independent rows and checks $B_t K_t=0$ on every row. By the [spanning property](mixed-rotation.md#the-two-rotation-poles-on-the-overlap), multiplication by $K_t$ detects the quotient by all ordinary simple rows. The only nonzero projections of each image are
$$
\begin{array}{c|r|c}
 \text{source degrees}&\text{chosen row}&t\text{ with } z_t K_t\ne0\\\hline
 (4,5,16)&675&(4,11,16)\\
 (4,8,13)&825&(4,13,14)\\
 (5,7,13)&1245&(7,11,13)\\
 (5,10,10)&660&(10,10,11)\\
 (7,8,10)&1185&(7,10,14)
\end{array}
$$
They have disjoint support. This proves the lower rank five and realizes all five possible pole-four classes. For the comparison below include all $24$ target profiles touched by the images or the primitives. The five projected rows then have $2117$ columns.

## Passive primitives at pole two

The simple Hessian pole kills every regular multiple of $h$. In the [passive transformation](mixed-trace-pair.md#the-whole-passive-transformation) this removes the translation and leaves $\bar f=f/d$, $\bar h=0$. For pole $r$ of $f$ the [profile equations](mixed-trace.md#supported-coefficients) become
$$
    n_1+n_2+n_3=33-2r,\qquad N=17-2r,\qquad p-2q=r-15 .
$$
Choose $d^{r-1}\Delta^7$ for the scalar numerator. In the gauge columns at $\widehat P_3+\bar f t$ denote the coefficient of $\bar f^i$ in degree $m$ by $D_m^{(i)}$. It acts in binary degree $m-2i$. Keep the variation of $G(z,Z)$ and of the vertical columns in the [binary recursion](singular-transition.md#the-binary-gauge-action). The extra bracket term is $\bar f\{t,W\}=-\bar f\partial_y W$. Starting with a kernel row $x_0=x$ of degree $n$, solve
$$
  x_e(D_{n+2e}^{(0)})^{\mathsf T}
     =-\sum_{i=1}^{e}x_{e-i}(D_{n+2e}^{(i)})^{\mathsf T}
            \qquad (1\le e\le r-1).
$$
The sum takes the nonconstant gauge terms of the power-series product. These rows have the original normalized weight. For target pole $r'$ use every distribution of $r-r'$ among the three factors, including two simultaneous first variations. The remaining power of $d$ is $r'-1\ge0$, so the rows extend over $d=0$. Its weight loss $2(r-r')$ cancels the increase of $N$. Hence the same $J$ coefficient tests the entire lifted row. The omitted powers of three and the symmetric factorials depend only on the target column.

The following double-pole profiles suffice:
$$
\begin{array}{ccc}
 (4,9,16)&(7,9,13)&(9,10,10)\\
 (7,10,12)&(4,8,17)&(8,8,13)\\
 (6,10,13)&(4,12,13)&(4,10,15).
\end{array}
$$
Use also the triple pole $(4,10,13)$, whose double-pole terms lie in the last line.

For a double pole write $(A,Y)$ for the ordinary double output and the simple output projected by the $K_t$. Take selected columns $C$ of $A$ and rows $L$ with $C[L]$ invertible. Solve $C[L]X=d_0Y[L]$ with nonzero integer $d_0$. For each selected row $w$ of the residual $d_0Y-CX$, the calculation verifies
$$
      C[w]C[L]^{-1}A[L]=A[w].
$$
Thus the corresponding difference of overlap rows kills **every** double column and gives the specified simple relation after scaling.

For the triple pole let $B$ denote its ordinary output, $G_g$ its double output in profile $g$ and $Y_3$ its projected simple output. For each of the three double profiles use the preceding pivot choice and let $K'_g$ span the right kernel of $A_g[L_g]$. Denote by $G_g^{\rm sel}$ the columns chosen for $C_g$. Apply the same reduction to
$$
      \left(\left(B,\ (G_gK'_g)_g\right),\
        Y_3-\sum_g G_g^{\rm sel}X_g/d_g\right) .
$$
The sum uses the three double profiles. A combination killing the first entry has zero triple output and double outputs in the spans of the respective pivot rows. Subtracting those pivot rows gives exactly the simultaneous correction in the second entry.

The [replay](mixed-rotation-five.log) selects $27$ double relations and $10$ additional relations using the triple pole. Appending the five projected images gives
$$
\begin{array}{c|r|r}
 \text{selected rows}&\text{rank}&\text{augmented rank}\\\hline
 27&27&28\\
 37&33&33
\end{array}
$$
For $R$ the $33$ independent rows and $Z$ the five projections, it solves and verifies $P R=d_0 Z$ with integer $P$ and $d_0\ne0$ on all $2117$ columns. The prime $1000003$ only selects minors. The remaining simple differences are ordinary boundaries by the kernel test. This proves the cancellation without needing the full rank of the passive trace.

Run `python3 -IB mixed-rotation-five.py | cmp - mixed-rotation-five.log` with Python FLINT.
