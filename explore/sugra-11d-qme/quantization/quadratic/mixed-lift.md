# The first mixed prolongation

Use [the first signed length](mixed-zero.md) and its notation. Suppose a count-three cocycle for the length-preserving differential $d$ extends one length further for $\partial_0$. After subtracting boundaries, let $P$ be the largest pole order at the initial length. Suppose also that at the next length there are no terms above $P$. At $D=T+12$ this second normalization follows from [the homogeneous step](mixed-one.md) as explained below.

Write $x$ for the top initial coefficient on $U,T_l$ after the two translation residues, with $x(S)=0$. Put $p=x(U)$ and $q_l=x(T_l)$, so
$$
 q_1=0,\qquad (l+2)q_{l+1}=T_l p-U q_l .
$$
Let $\chi$ be the coefficient on the grade-one fields at pole $P$ and rotation pole one. There is an explicit test for the next equation. At $D=T+12$ **all** its unknowns are uniquely determined over the original polynomial quotient after the indicated normalization. Failure of any of the polynomial divisions or residual equations below obstructs this choice of $x$.

## The binary actions

Use $H=\sum_{i+l\ge3} K_{i,l}y^it^l$, $H_0=H(y,0)$, $I=\int_0^t H(y,v)\,dv$, and $I_y=\partial_y I$. Use the [binary gauge formula](singular-transition.md#the-binary-gauge-action), with $Z=zy+H$. On the grade-one fields $V,C_j,W_m$ of [the homogeneous calculation](mixed-one.md#the-two-vector-grades), the **coefficient** action is
$$
 \begin{aligned}
 V H&=\{H,I_y\},& W_m H&=-y^m H H_t,\\
 C_j H&=-\frac j2 y^{j-1}H^2-\{H,M_j\},&
 M_j&=y^j I+\frac{3}{j+1}y^{j+1} I_y-3y^j tH .
 \end{aligned}                                                    \tag{1}
$$
The first summand for $j=0$ is zero. Here $0\le j\le2$, $m\ge0$. Indeed choose the binary Hamiltonians $W$ for $V,C_j,W_m$ respectively as
$$
 zt-I_y,\qquad -\frac3{j+1}zy^{j+1}t+M_j,\qquad
 -\frac{y^{m+1}H}{m+1}-\frac{zy^{m+2}}{(m+1)(m+2)} .
$$
These choices cancel the positive powers of $z$ in $\partial_z G(z,Z)+\{Z,W\}$ for $G=-z^3/3,z^{2-j}R^{j+1}/(j+1),0$, in that order. The coefficient action has the opposite sign to the potential variation. Relative to [the zero integration constants](mixed-anchor.md#normalization-and-the-binary-anchor) our $W_m$ is changed by
$$
             \sum_{i\ge2}\frac{i+m+1}{m+1}K_{i,0}T_{i+m}.
$$
Indeed our binary Hamiltonian differs by $-y^{m+1}H(y,0)/(m+1)$, with the quadratic term included before passing to the top pole. This triangular change preserves the length filtration and keeps $V,C_j$ fixed. The terms involving $K_{i,0}$ in (3) below use this choice.

On the derivative variables the only further nonzero action is
$$
                        V F=6a B+b C.                              \tag{2}
$$
In fact insert $H+ft+\alpha y^2+\beta yt+\rho t^2$ in the potential variation. Only $V$ can give a supported output from one supported and one regular factor. Its quadratic part linear in $f$ is $f\partial_y^2\int_0^t H_3(y,v)\,dv=f(6ayt+bt^2)$. Passing to derivative coordinates gives (2). No grade-one action in (1) raises $P$.

## The bracket terms depending on the potential

At zero supported variables the brackets with $U$ are exactly
$$
 [U,V]=-C_0,\quad [U,C_0]=4C_1,\quad [U,C_1]=3C_2/2,\quad
 [U,C_2]=0,\quad [U,W_m]=-(m+3)W_{m+1}.
$$
For $l\ge1$ the brackets with $T_l$ are
$$
 \begin{aligned}
 [T_l,V]&=-l(l-1)W_{l-2}
      +\sum_{i\ge3}(i+l)(i+l-1)K_{i,0}T_{i+l-2},\\
 [T_l,W_m]&=0,\\
 [T_l,C_j]&=\frac{3(l+j)(l+j+1)}{j+1} W_{l+j-1}\\
 &\quad -\sum_{i\ge3}(i+l+j)\left(1+\frac{3(i+l)}{j+1}\right)
                    K_{i,0}T_{i+l+j-1}.
 \end{aligned}                                                    \tag{3}
$$
Omit the first term at $l=1$ in the first line. To see this, write $Y=y^l\partial_t$. The difference between $Y$ acting on the primitive and replacing $H$ by $YH$ in it is $y^l H_0$. For its $y$ derivative this difference is $-l y^{l-1}H+(y^l H_0)'$. For $tH$ it is $y^l H$. Since $Y$ preserves the binary bracket, the potential variation of $[T_l,C_j]$ is
$$
 \left\{H, y^{j+l}H_0+\frac{3y^{j+1}}{j+1}(y^lH_0)'
                 -\frac{3(l+j+1)}{j+1}y^{j+l}H\right\}.
$$
This gives the last line of (3). Using $-I_y$ gives the first line. The $U$ brackets follow by substituting $yH-y^2H_y+2ytH_t$ into the same primitive, giving $-yI-y^2 I_y+2ytH$. Here $-y^2\partial_y+2yt\partial_t$ also preserves the bracket. The computed actions identify the brackets on the dense noncube locus by [exactness on vectors](mixed-simple.md#exactness-on-vectors), hence polynomially. There is no trace on the two translation duals. In fact (3) with $l=0$ gives no $T_0$ component, and the bracket with $\partial_y$ has no $\partial_y$ component since the planar Hamiltonians have fixed grade.

## Polynomial elimination

Use the same pole form $\ell$ as in the homogeneous calculation. For a degree-zero field $X$ and a grade-one field $G$, split (3) into grade-one and grade-zero terms by the vector on the right. The required equation is
$$
 X\chi(G)-Gx(X)-\chi([X,G]_1)-x([X,G]_0)=\ell(G)y(X).          \tag{4}
$$
Here $y$ is taken from the next lower $P$ at rotation pole two with sign absorbed. Indeed the terms at the initial length cannot contribute from lower $P$ by (1)–(2). The other terms are the homogeneous pole calculation. At $D=T+12$ one may first remove any larger poles at the next length exactly as in that calculation, since no source occurs there. At pole $P$, reduce to the two translation duals and rotation pole one by the same leading Koszul argument. These operations use only boundaries beginning at the next length.

Write $w=\chi(V)$ and $w_m=\chi(W_m)$. Normalize $w$ to be independent of $F$ by subtracting a multiple of $\ell$. For $l\ge1$ set
$$
 M'_l=V q_l+\sum_{i\ge3}(i+l)(i+l-1)K_{i,0}q_{i+l-2}-T_l w .
$$
Equation (4) gives
$$
 \begin{aligned}
 S w&=\left.\sum_{i\ge3} i(i+1)K_{i,0}q_{i-1}\right|_{F=0},&
 F y(S)&=-M'_1,\\
 (m+2)(m+1)w_m&=M'_{m+2}+F y(T_{m+2}),&
 2 T_l w_0&=2 W_0 q_l-A y(T_l).
 \end{aligned}
$$
On the first line $S$ maps weight $+1$ to $-1$ at $D=T+12$, so is bijective. At $D=T+8$ add the [free weight $-1$ kernel](mixed-one.md#the-shear-character). Combining the second line at $l=2,m=0$ gives
$$
                 (2A+F T_2)y(T_2)=2 W_0 q_2-T_2 M'_2 .           \tag{5}
$$
This determines $y(T_2)$ recursively at increasing $F$ powers: at $F^i$ the new coefficient is multiplied by $(i+2)A$, a nonzero divisor. The divisions must be polynomial and the last coefficient must obey (5) as well. Thus $w_0$ is determined. Then the last equation gives $y(T_l)$ for every $l$, and the preceding equation gives all $w_m$. Continue with
$$
 \begin{aligned}
 A y(U)&=2 W_0 p-2U w_0-6w_1,\\
 \chi(C_0)&=F y(U)-U w+V p,\\
 4\chi(C_1)&=U\chi(C_0)-C_0 p+3B y(U),\\
 3\chi(C_2)&=2U\chi(C_1)-2C_1 p .
 \end{aligned}
$$
Finally test every equation (4), in particular
$$
 T_l w_m=W_m q_l,\quad U w_m+(m+3)w_{m+1}=W_m p\quad(m\ge1),
 \qquad U\chi(C_2)=C_2 p .
$$
This elimination neither assumes polynomial division by a chosen minor nor treats (4) as sufficient for any later pole or length equation.

Run `python3 -IB mixed-lift.py | cmp - mixed-lift.log` with SymPy. The [replay](mixed-lift.log) polarizes (1) on two monomials with arbitrary exponents. It checks all ten bracket families, splitting on whether each $t$ exponent vanishes to retain the integration constants in (3).
