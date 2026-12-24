# Allowing the previous three bulk coefficients to move

Take the [calibrated strict theory](uniform.md) at unit cubic coupling. Use $u=\hbar^2$ and $\lambda^3=u/(14\,155\,776\pi^{10})$, of orders three and one for $u$ and $\lambda$ respectively. Let $R(S)$ be the [interior defect](wall/heat.md#the-two-identities) and $Q=\{I,-\}$ its tree linearization. Keep the initial segment
$$
                        I+\lambda J+\lambda^2K-uB
$$
fixed. All tests below are on arbitrary polynomial jets, including vanishing field strength. They use $A'$, the invariant strict integrated symbols with positive vector derivatives, field strengths and no further insertion conditions. The [matching argument](uniform.md#a-common-tower-of-representatives) restores the ten Ward equations when these tests succeed. No wall extension is assumed.

**For every $k\ge7$, once the equations hold through $k-1$, extension to $k$ with the orders through $k-4$ fixed is a linear problem.** The obstruction lies in a subquotient of the ordinary cohomology group. Its definition for every $k$ uses only $J,K,B$ and the derivative of the classical two-loop contact. The specific vector tested there depends on the lower solution and on the higher contacts.

## The linear equations

Keep powers of the coefficients in the terms. At order $j$ use $\lambda^a u^b$ with $j=a+3b$, $0\le a\le2$. Use $p$ to label the difference from the interaction arity. A term of degree $p$ has arity $2j+3+p$, odd form count and integrated principal weight $10j-5$. Thus interactions have $p=0$ and residuals $p=1$. The following maps raise $p$ by one and order by the indicated subscript:
$$
 \begin{aligned}
 L_0&=Q, &L_1&=\lambda\{J,-\},\\
 L_2&=\lambda^2\{K,-\},&
 L_3&=u\left(\mathcal O'_2(I)-\{B,-\}\right).
 \end{aligned}                                                   \tag{1}
$$
Here $\mathcal O_l$ is the unrooted contact at $l$ loops and primes denote derivatives with respect to its input, using the graded insertion convention of the interior identity. All four maps preserve $A'$ by [strict reduction](../curvature-coupling/fourth-order/#strict-reduction-and-translations). They are precisely the first four terms of $R'_S$, for any extension $S$ of the fixed initial segment.

Suppose $S$ solves through order $k-1$. For $k\le j\le k+3$ write $A_j$ for the order-$j$ term of $R(S)$, including its power of the coefficients. Take $S$ zero at the omitted orders if desired. Bianchi says
$$
            \sum_{i=0}^s L_i A_{k+s-i}=0,
                    \qquad 0\le s\le3 .                          \tag{2}
$$
Let $Z_k$ consist of the $A_k$ admitting some $A_{k+1},A_{k+2},A_{k+3}$ in these equations. Computing $Z_k$ requires no higher contact. The actual residual is in $Z_k$ even without evaluating the three later coefficients.

For changes $G_j$ of the interaction at $k-3\le j\le k$ form
$$
       \sum_{i=0}^s L_i G_{k-3+s-i}=0,\quad 0\le s<3,\qquad
       \Delta_k=\sum_{i=0}^3 L_i G_{k-i}.                         \tag{3}
$$
Let $B_k$ be the space of such $\Delta_k$. Indeed two changes first meet at order $2(k-3)>k$. Consequently (3) gives the exact conditions for retaining the lower equations and the exact change at $k$, with no term omitted at any of these orders. In particular $B_k\subseteq Z_k$ by applying (2) before and after a change. This inclusion needs only a solution through six, independently of later choices. For that version let $D$ be the full derivative at a sixth-order solution with arbitrary higher extension. Differentiating $R'_S R(S)=0$ shows that $D^2$ is a double insertion with one entry $R(S)$, up to sign, so has order at least seven. For $G$ starting at $k-3$, $D^2G$ starts at $k+4$. The first possible term of $DG$ is at $k$ by (3), and gives the required lift through $k+3$.

The obstruction with this freedom is exactly
$$
                       [A_k]\in Z_k/B_k .                         \tag{4}
$$
It is independent of all three preceding choices when the terms through $k-4$ agree. Two such lower solutions differ by changes satisfying (3), so their residuals differ by $B_k$. In particular, at $k=7$ the test is independent of *every* choice above the specified first three terms. The terms $QG_k$ show that (4) is a subquotient of
$$
                     H^{2k+9}(E(5|10))_{10k-15}
$$
by [translation comparison](../curvature-coupling/third-order/constant-forms/tower/translation.md). The first equation beyond closure in (2) tests the kernel of the induced $\{J,-\}$. Taking only $G_{k-1},G_k$ in (3) divides by its image. The second and third equations retain the additional changes using $K$ and the two-loop insertion. Replacing $L_3$ by the bracket alone would drop a term at the physical loop order.

For a rank test let $M$ be the matrix in (2) on its four inputs, and $M_+$ its last three block columns. Let $N$ be the matrix in (3) including its last output and $N_-$ its first three block rows. Write $c$ for the dimension of the order-$k$ degree-one space. Then
$$
 \dim Z_k/B_k=c-\operatorname{rank} M+\operatorname{rank} M_+
                      -\operatorname{rank} N+\operatorname{rank} N_- .
$$
The first difference subtracts exactly the solvability conditions on $A_k$ after eliminating the three later terms. The second is the dimension of the last output on the kernel of the preceding three. For an actual residual it suffices to append the column $(0,0,0,-A_k)$ to $N$ and test that its rank is unchanged. One may truncate the last block row of $N$ to $w\le2k-1$ for this latter test, by the [two terminal equations](uniform.md#one-more-strict-order). The full lower rows must be retained.

If a sixth-order solution exists and all the quotients in (4) vanish for $k\ge7$, successive corrections give a single formal strict solution. At each order $j$, no step beyond $j+3$ can change it. More generally, the same conclusion follows if the actual classes vanish at every step for the choices made. This argument does not prove vanishing of these quotients.

## The seventh-order class

Use $C$ for the fourth coefficient with sign $-\lambda u C$, followed by $+\lambda^2 u I_5+u^2 I_6$. At arbitrary cubic coupling $g$ the order-seven residual is $\lambda u^2 R_7$, where
$$
\begin{aligned}
 R_7={}&\{J,I_6\}+\{B,C\}
          +\mathcal O'_4(I)J-\mathcal O'_2(I)C-\mathcal O''_2(I)(J,B)\\
 &+\frac{g}{14\,155\,776\pi^{10}}\left(
 \{K,I_5\}+\tfrac12\mathcal O''_2(I)(K,K)
 +\tfrac12\mathcal O'''_2(I)(J,J,K)
 +\tfrac1{24}\mathcal O''''_2(I)(J,J,J,J)\right).
\end{aligned}                                                     \tag{5}
$$
The four-loop term marks a single one of 22 vertices. The two-loop insertions partition four among twelve vertices. The three mixed brackets partition seven. No unmarked six-loop term can occur before order nine.

At $g=1$ write the changes at orders four through seven as
$$
             \lambda u U,\qquad \lambda^2u V,\qquad u^2 W,
                           \qquad \lambda u^2 Y .
$$
Thus the new fourth coefficient in the previous sign convention is $C-U$. Equations (3) and (5) become
$$
\begin{aligned}
 QU&=0,\\
 QV+\{J,U\}&=0,\\
 QW+\frac{\{J,V\}+\{K,U\}}{14\,155\,776\pi^{10}}&=0,\\
 QY+\{J,W\}+\frac{\{K,V\}}{14\,155\,776\pi^{10}}
             +\mathcal O'_2(I)U-\{B,U\}&=-R_7 .
\end{aligned}                                                     \tag{6}
$$
These are necessary and sufficient on the stated strict branch with its first three terms fixed. The last equation has eighteen inputs, integrated principal weight 65 and ordinary degree 23 at weight 55. Only $w=1,3,5,7,9,11,13$ are independent there. The remaining counts $15,17$ follow by extension. In particular one need not preselect a privileged sixth-order primitive.

## The first possible odd auxiliary contribution

Assume only for this comparison that the [auxiliary bulk projection](wall/branch.md) solves through $t^{14}$ and determinant order thirteen simultaneously. Remove powers one, three and five and match the prescribed $\lambda J,\lambda^2 K,-uB$ by the generator flows. The coefficient $A$ of $t^7$ is a closed integrated term of arity ten, even form count and weight thirty. In fact the odd equations through thirteen on the retained counts are the four homogeneous equations on $t^7 A$ and its three successive odd coefficients using (1). The only omitted count at these four odd powers is $w=16$ at power thirteen. A term involving three such odd powers starts at 21. The first possible interaction of two occurs in the tree at fourteen. Consequently $[A]$ lies in
$$
              H^{10}(A')_{30}\cong H^{15}(E(5|10))_{20}.
$$
The even terms through twelve solve the physical equation through six. The order-fourteen equation on the retained counts reads
$$
 \lambda u^2(QI_7+R_7)+\tfrac12 t^{14}\{A,A\}=0.
$$
Indeed every other pair of odd orders at fourteen uses an eliminated power, and a loop adds at least six powers. The [wall calibration](wall/initial.md) at unit coupling gives $\lambda=-t^2/6$, $u=-2^{16}\pi^{10}t^6$. Hence on these counts
$$
             QI_7+R_7=\frac{3}{2^{32}\pi^{20}}\{A,A\}.           \tag{7}
$$
Here $I_7$ means the retained coefficient divided by the scalar prefactor of $\lambda u^2$. As $QA=0$, the difference of the two residuals in (7) is closed on all counts. The terminal extension applies to this difference, so (7) identifies the class of $\lambda u^2R_7$ in (4) with the class of the displayed self-bracket times $\lambda u^2$. In particular the full bracket belongs to $Z_7$ after that multiplication. Changing $A$ by a $Q$-boundary changes its self-bracket by a $Q$-boundary, by the graded derivation rule. The [weight-twenty vanishing](odd/sextic/restriction.md) gives $A=Q(Z_0+Z_2+Z_4+Z_6+Z_8)$ on all counts. Thus the [three generator flows](odd/sextic/#the-physical-interaction) remove this entire source. Under the auxiliary existence hypothesis of this section, (6) follows. The hypothesis still requires the determinant-eleven, -twelve and -thirteen equations at the relevant powers.

The argument extends to any $r$ preceding orders with $2r<k$. Use $L_i$ through $i=r$ from the actual input and the corresponding $r+1$ equations in each direction. The square of the derivative starts at order $k$, and the first quadratic change starts at $2(k-r)>k$. Thus the same proof gives the criterion for changes fixing the orders below $k-r$. At $r=3$ the maps are independent of every unknown correction beyond the initial segment at all future orders.

Run `python3 -IB filtered.py | cmp - filtered.log` for the [coefficient and grading checks](filtered.py).
