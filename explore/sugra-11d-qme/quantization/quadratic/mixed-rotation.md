# The first rotation transition with three jets and simple passive poles

Take the [noncube scalar calculation](mixed-four.md) at weight $55$ and output degree $20$. Work at **exactly three higher factors** in the [higher-factor filtration](mixed-trace-pair.md#filtration-on-the-overlap-and-support), and in the transverse scalar part killed by both $f$ and $h$. Thus the two passive factors are $1/(fh)$. Keep rotation poles three and two, quotienting out pole one.

**The connecting map from count three at rotation pole three to count four at rotation pole two is zero.** In particular this part of the rotation term on $u_{11}$ cannot by itself produce any of the [66 remaining coordinates](mixed-trace-three.md). The calculation is over the rationals.

The simple passive part is preserved on this graded piece. Indeed the transverse passive parameters change by the [base transformation](mixed-trace-pair.md#the-whole-passive-transformation) on the family with no higher coefficients. The joint simple pole transforms by the two leading factors. Every change in the base caused by fixing the higher coefficients adds a higher factor and drops out. This also explains the limitation of the statement. A class with deeper passive poles can induce a simple pole. Corrections from higher rotation poles, fewer higher factors and the two varied differentials in the [input equations](mixed-four.md) are separate terms.

## The two rotation poles on the overlap

Use the [support map](mixed-trace.md#supported-coefficients) on $U$ with $V=D(I)\cup D(J)$ and $Z=U-V$. On the two affine opens and their overlap the only cohomology is at count two. With support on $Z$ the only count is four. These comparisons on the present transverse pieces follow by the same gauge pairs and the two translation residues, keeping the higher linear coordinates and the passive simple pole. Consequently the kernel and cokernel of the overlap-to-support map give counts three and four, respectively, with the overlap source taken modulo the two affine restrictions. For pole $u$ the [weights](mixed-trace.md#supported-coefficients) are
$$
\begin{array}{c|ccc}
 u& n_1+n_2+n_3 & m & N \\ \hline
 3&28&1&13\\
 2&31&-1&15 .
\end{array}
$$
Here the $n_i$ are the higher jet degrees, $m$ is the required cubic degree, and $N$ is the support level. The pole-three source has the weights of the lifted coefficient, before multiplying by $\gamma^2$.

Use [the polynomial rows](mixed-trace.md#rows-from-the-overlap) $\Phi_{n,v}$ of normalized weight $v$. On either diagonal the overlap classes are spanned by
$$
       \frac{\Delta^7}{I^xJ^y}\prod_{i=1}^3\Phi_{n_i,v_i},
       \qquad x,y\ge1,\qquad
       2x+3y=\sum_{i=1}^3 v_i+28-m.                             \tag{1}
$$
The common residues and passive poles are implicit.

Here the spanning property on the **source** is important. Before imposing the torus character, localize further at $d$. Translation of $t$ removes $c$ and the normalized [polynomial kernel basis](singular-transition.md#transition-matrices-over-the-punctured-plane) applies. In this frame each ordinary overlap coefficient is a sum of products of the three rows with Laurent polynomial coefficients in $d,I,J$. The weight equation $p-2q=-14$ in the support map forces the power of $d$ to be $-14$ when no $\Delta$ is used. Hence multiplying by
$$
                    (J^2-4I^3)^7=27^7d^{14}\Delta^7
$$
puts every such coefficient in the span of the numerators of (1) over the Laurent ring in $I,J$. This equality extends over $d=0$ since both sides are regular there and the transverse scalar bundle has no $d$-torsion.

For an overlap section choose $M$ so that multiplying it by $J^M$ extends it to $D(I)$. Such an $M$ exists by localization of the affine scalar module. On $D(I)$ take the homogeneous inverse of $(J^2-4I^3)^7$ modulo $J^M$, obtained by truncating the binomial expansion in $J^2/(4I^3)$. Multiplication first by the displayed power and then by this inverse changes the given section only by an affine restriction. Finally terms with a nonnegative power of $I$ or $J$ extend to one of the two opens. This proves (1).

## Lifting the kernel rows

Use the normalized cubic $\widehat P_3=Jy^3/27-Iy^2t/3+t^3$. Under the change of binary potential to $d^{-1}H(dy,t-cy/3)$, the [binary anchor](mixed-anchor.md#normalization-and-the-binary-anchor) transforms with **unchanged** $\gamma$. In its Hamiltonian formula replace $G(z,R)$ by $d^{-1}G(z,dR)$ and $W(z,y,t)$ by $d^{-1}W(z,dy,t-cy/3)$. The binary determinant of the argument change is $d$, so each of the three terms of the anchor acquires exactly the same scaling.

Let $D_j$ be the gauge outputs in degree $j$ at $\widehat P_3$ with one row per gauge direction. Write $F_j$ for the coefficient of $\gamma$ in these outputs. It has binary degree $j-3$. For a normalized kernel row $x$ of jet degree $n$ solve
$$
 xD_n^{\mathsf T}=0,\qquad
 x' D_{n+3}^{\mathsf T}=-xF_{n+3}^{\mathsf T}.                      \tag{2}
$$
For the computation let $W_s$ be the coefficient of $z^s$ in the ordinary binary Hamiltonian. The variation $W'_s$ has zero integration constants. The positive powers and the constant output in (2) use, respectively,
$$
 \partial_t W'_{s-1}=-\{\widehat P_3,W'_s\}-(s+1)W_{s+1}
       \quad(s\ge1),\qquad
 F_j=\{\widehat P_3,W'_0\}+W_1 .
$$
For the vertical columns use the integration constants of the [binary columns](singular-transition.md#the-binary-gauge-action), keeping those constants fixed in the variation. They give a basis by the triangular change of binary Hamiltonians. Compensating the low-degree components of the positive gauges has no higher output on the cubic family.

If $x$ has normalized weight $v$, $x'$ has weight $v-2$. The [calculation](mixed-rotation.py) solves (2) using only powers of $I$ in denominators and checks the unperturbed columns against the independent recursion. Transform $x'$ by the same formula as $x$ but acting on degree $n+3$. Thus the variation of (1) is regular also at $d=0$. The lifted row satisfies the required gauge equations there by polynomial continuation. In a product use the sum of the three single changes, including all contributions when jet degrees coincide.

The two support maps on representatives now have the form
$$
             (a,b)\longmapsto(aA,\ aG+bB).                       \tag{3}
$$
Here $a$ lists pole-three rows and $b$ lists pole-two rows. The matrices $A,B$ are the ordinary traces and $G$ is the variation just calculated. The residue prescription is identical in both parts of each lifted row. Indeed the weight decrease by two in $x'$ cancels the increase by two in $N$. The coefficient of $c^2$ in the reduction of $c^i$ modulo $c^3-3Ic+J$ satisfies
$$
     t_0=t_1=0,\qquad t_2=1,\qquad t_i=3I t_{i-2}-J t_{i-3}
               \quad(i\ge3).
$$
Set $I=1$ and retain every separate power of $J$. Homogeneity recovers the power of $I$ even when it is negative. On ordinary target rows these are precisely the coefficients with allowed denominators in (1), ignoring zero rows. On the lifted source some additional powers of $J$ can have zero ordinary part. They too are kept in the test.

## Exact zero of the connecting map

For every source triple and every distinct target triple in (3) choose a subset of the rows of $B$ and let $K$ have columns a rational basis of its right kernel. The check selects columns $A_0$ of $A$ and produces an integer matrix $R$ and a nonzero integer $d_0$ with
$$
                       A_0 R=d_0 G K .                            \tag{4}
$$
The prime $1000003$ selects minors only. The kernel, the solve and the final product comparison in (4) use exact arithmetic. The symmetric-coordinate sum over equal target degrees omits the same factorial denominator in $B,G$, and the powers of three removed from $d=(c^2-I)/3$ scale their support columns together.

For any $aA=0$, (4) gives $aGK=0$. Thus $aG$ lies in the row span of the selected ordinary target rows. Choosing $b$ in (3) cancels it, which proves the assertion. The calculation checks $81$ such blocks on all $30$ source triples and $40$ target triples. It does not require an upper rank inferred from reduction modulo a prime.

Run `python3 -IB mixed-rotation.py | cmp - mixed-rotation.log` with Python FLINT. The [log](mixed-rotation.log) gives the support dimension at pole three, the number of selected independent source columns and the right nullities of the selected target rows in order of the distinct jet degrees varied.
