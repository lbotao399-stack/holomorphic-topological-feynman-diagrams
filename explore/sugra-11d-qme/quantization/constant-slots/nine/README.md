# Nine constant field strengths in the seventh equation

Start with the [ten-constant choice](../ten/). At unit cubic coupling the current thirteen-form defect $A$ satisfies $d_0A=0$, $I_{10}A=0$. Here $I_j$ is the coefficient of $t^j$ after replacing the closed field strength $F$ by $F+tf$ for an arbitrary constant two-form $f$. The differential $d_0$ is transport by the divergence-free field $X$. A polynomial change to the thirteen-form input alone gives
$$
 A=(R_7)_{13}+d_2Y_{11}+d_0Y_{13},\qquad
 d_0 A=0,\qquad I_j A=0\quad (9\le j\le13).
$$
All six lower equations use the same representatives as before. The thirteen-form equation still has to be solved at lower constant degrees.

## Ordinary normal transport

The [normal reduction](transport.md) gives an ordinary polynomial transport primitive on the stabilizer if the remaining point tests vanish. With one nonvertical label the [two frozen waves](one.md) exclude the last possibilities. For all vertical arguments let $h$ be the strict cochain degree at the point. The [degree-zero test](transport.md#strict-degree-zero-from-two-commuting-families) and [single-wave calculation](single.md) exclude $h=0,1,2$. For $h=3,4,5$ use the following tests with two frozen waves.

| $h$ | Active labelled fields | Last check |
|---:|---:|---|
| 3 | 3 | [Transfer and direct brackets](three/) through weight eight, with both actions on the frozen fields |
| 4 | 2 | [Highest weights](strict/) and [four polynomial boundaries](four/) on the 416 early frame directions |
| 5 | 1 | [Highest weights](strict/) and [five-strict frame](five/) including the last quadratic cup at $(9,0,0)$ |

These exhaust the [ordinary rows](transport.md#ordinary-rows-with-the-exterior-square-tensor). The primitive can be positive on every active form by [diagonal insertion](positive.md). The following argument returns to the unrestricted eleven-dimensional polynomial coefficient.

## Shifted equations

Put $C=I_9A$ and $P=I_8A$. The shifted equations are
$$
 D^-_f C=0,\qquad d_0C+D^-_fP=0,\qquad D^-_fF=-\partial\iota_Xf .
$$
Here $C$ has five vectors and four active forms, all positive by polarization and the [simultaneous positivity calculation](../normal/#actual-changes-and-the-extra-linear-tests). Its momentum degree $44$ exceeds the origin bound five. Use the same rank-two restrictions, with normal space $K=\ker f$ and the four commuting labels $W$ for normal two-forms.

## Eight-slot lift

Use a positive polynomial $T(f)$ on four vectors and four forms, of momentum degree $43$ and degree nine in $f$, with $D^-_fT=0$. Substitute $F$ for the nine explicit constants in a positive density representing $T$, giving $Z$. Then
$$
 \begin{aligned}
 I_9Z&=T,\qquad I_{10}Z=0,\\
 I_{10}d_0Z&=D^-_fT=0,\qquad
 I_9d_0Z=d_0T+D^-_fI_8Z .
 \end{aligned}                                                    \tag{1}
$$
Replace $A$ by $A-d_0Z$ after each lift.

In the [extension table](../normal/extension.md#eight-and-nine-slots) this is $m=8$, $q=4$, with table parameter $s=10$, since $q+s-5=9$. The [four-vector lift](../normal/eight.md#lowering-primitives) applies. On the spanning open, contraction by the three independent normal rows of the marker space generates the joint kernel of $\kappa_b W=[b,X]$. With eight normal labels this kernel in marker degree four is the fourth exterior power of a space of dimension five. With one Hamiltonian or extra linear label, the seven remaining normal labels give dimension four, so the same product gives its top exterior power. Thus a positive equivariant $\kappa$-closed primitive can be prescribed first vertically, then on one Hamiltonian keeping the vertical value zero, then on the extra linear argument keeping both earlier values zero.

In detail the [kernel of the vertical projection](../normal/extension.md#hamiltonians-and-the-additional-linear-field) has a Hamiltonian quotient with the square of its plane momentum ideal and a linear submodule with values in $T_f^*$. This last module has mixed submodule and scalar quotient. On all these layers the least normal part is at least seven and the largest plane part at most five. The fixed-fibre depths are at least five on the vertical part and four on each nonvertical support. The cited shear and depth bounds give the first cohomology vanishings on the separate layers and the second cohomology vanishing on the all-$W$ term of exponents $(5,7)$. Hence the scalar value lifts first and the mixed difference lifts next, with the actual triangular shear action. The ambient discarded depth is at least seven. These are polynomial lifts by the [section comparison](../normal/extension.md#section-at-the-orbit). A lowering boundary vanishes on ordinary stabilizers and cannot change the extra linear test, since lowering a positive form produces vector order at least two.

## The tests in order

All ordinary stabilizer arguments preserve $f$, so their $D^-_f$ terms vanish. Take zero, one and two plane Hamiltonians successively. Each bracket or form action involving a Hamiltonian uses an earlier restriction. The remaining equation is ordinary normal closure. By the transport result above and [positive insertion](positive.md), choose $d_0 B=C$ on the current test, with $B$ positive and $\kappa$-closed. Use (1) on the first two tests. With two nonvertical arguments the primitive has six normal labels, so its joint kernel is the fourth exterior power of a space of dimension three, zero. The same argument makes the two-Hamiltonian value of any subsequent lift with zero vertical and one-Hamiltonian values zero.

For traceless linear fields $L,M$ use [linear insertions](../ten/#extra-linear-fields) $J_L,J_M$. The calculation there applies verbatim since differentiating the coefficient of the shift retains the binomial multiplicity. In particular
$$
 \begin{aligned}
 d_0J_L C+D^-_fJ_L P&=0,\\
 d_0J_MJ_L C+D^-_fJ_MJ_L P&=J_{[M,L]}C,\\
 J_LI_9d_0Z&=-d_0J_LT-D^-_fJ_LI_8Z .
 \end{aligned}
$$
Here the anticommutator $\{J_L,D^-_f\}=-\iota_{\mathcal L_L f}$ inserts a constant on an active form, so the $J$-restrictions of $C$ remain lowering cycles by positivity. After the ordinary restrictions vanish, a linear argument enters through $\mathcal L_L f$ by the [single-slot description](../normal/detection.md#single-slots-on-the-rank-two-orbit). Indeed a linear stabilizer is a sum of vertical and plane Hamiltonian linear jets, already tested.

First use one linear argument and vertical remaining vectors. Test the plane-area line and then the mixed quotient. For $d_0 B=J_L C$ prescribe $J_LT=-B$ in (1), using the two lifts above in this order. The minus sign follows from the last insertion identity. Then allow one Hamiltonian with the linear argument. The primitive vanishes by the six-label test. Finally with two linear arguments the right side $J_{[M,L]}C$ is now zero on the remaining vertical vectors. The successive components of the exterior square of the tangent quotient have zero primitive by the same six-label test.

## Nine-slot detection

Now use the [same table](../normal/extension.md#eight-and-nine-slots) at $m=9$, $q=5$, $s=9$. Since every restriction is zero, $C=D^-_f T(f)$ for a positive polynomial with four vectors, five active forms and **eight** explicit constants. Replacing the eight constants by $F$ gives $I_8Z=T$, $I_9Z=0$, hence $I_9d_0Z=C$ and $I_{10}d_0Z=0$. Subtracting this last $Z$ from the thirteen-form input preserves the six earlier equations. Its $d_2$ contribution remains in the fifteen-form equation.

## Replay

The three-strict transfer and its rational checks were developed with the independent reviewer `six_recheck`, the five-strict frame, incoming ranks and last cup with `ten_check`. With Python 3.11 or later, NumPy, python-flint and a C++20 compiler, the first command checks the saved transfer bounds, small direct tests, scalar frames at two primes and rational witnesses. The second also regenerates the larger matrices and frame calculations. The [two highest transfers](strict/) give identical per-type ranks when the trial columns are compressed before or after choosing the weight-nine slice.

~~~sh
sh replay.sh
sh replay.sh --full
~~~
