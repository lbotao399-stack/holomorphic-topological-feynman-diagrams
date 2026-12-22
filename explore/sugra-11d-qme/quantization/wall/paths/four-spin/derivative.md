# Two additional derivatives on the currents

At determinant nine with no vector arguments and effective gauge degree eighteen, let $q_c$ be the degree of the external closed currents in the [separated layer](plane.md#separating-the-active-factors). Let $s$ count their total derivatives beyond the exterior first-jet representatives. For $s=0,1,2$ the higher resolution quotient of the four-spinor gauge coefficient contributes nothing. The $s=0$ proof below gives a second calculation of [the one-tail result](tail.md). At $s=1$ it covers a differentiated $D$ or $C_4$, and at $s=2$ it covers either two further derivatives on one current or one on each of two currents. All undifferentiated powers are allowed throughout.

Use the linear joining and insertion page. The three momentum strips have total size $27-i-s$. Family $C$ has no currents and is treated [separately](double.md). For $A$ the extra one-row test one degree earlier has $19-q_c$ open letters. At most $1+s$ letters can lie below the first two rows, by the three momentum strips. The [first-head count](tail.md#resolving-the-coefficients) gives
$$
              2(18+j)\le 19-q_c+8+3(1+s).
$$
For $s=0$ the right side is at most thirty. For $s>0$ use $q_c\ge2$, so it is at most thirty-four. This justifies the same middle-weight extension.

## Balanced weights

Apply [the separation of all three singleton columns](vector.md#separating-the-three-singleton-columns). At $A$ use $\beta=b,\ q'=18$ and at $B$ use $\beta=-1-b,\ q'=19$. Keep the notation and the [integer tests](vector.md#the-remaining-labels) there, with $E$ still including $q_c$. Thus
$$
  E\ge q_c,\qquad M\le E-q_c,\qquad W+Z\ge2M-E+q_c .
$$
When the first pair of the seven-row calculation is omitted the bound is $E+q_c\le2(q'-16-j)$. The spatial target is $(9,9,9,9,9)$, so the two row-sum thresholds are eighteen and thirty-six. In either row estimate add $s$ on the available side for the extra current derivatives. These bounds require no projection onto a particular symmetry of the differentiated currents. They apply to the entire tensor product, hence also to the actual closed-current jets.

The [enumeration](derivative.py) gives [seven profiles](derivative.log) with no extra derivative, none with one, and a single profile with two. All profiles with $b\ge2$ on $A$ are absent.

## The constant-current test

All seven profiles have $q_c=0$. The $B$ profile has $\alpha=(6,6,2,2,2)$, the exterior fifth power of $X_{13}$ and a horizontal strip of size four on the commuting $3,\tau$ column. The second row cannot exceed seven. On $A$ the $X_{13}$ power is four and there are at most three exterior columns from $R,R$ singletons. Thus $\alpha_2\le4$ is excluded by the required second row nine, using one-based spatial rows. The remaining two profiles have $b=1,\ n=3,\ \alpha_2=5$ and no other marks. After the $X_{13}$ column each requires all three singleton columns to add a box in the second row. Consequently the complementary type of the three singleton and three momentum columns has fourth row three and fifth row zero. Indeed the second row before them has to be six, and the first is nine because all three singleton entries are needed in the second row.

In the dual Koszul calculation this space is spanned by products of flag minors, by applying the row and column symmetries before imposing the odd permutation signs. Each of the three height-four minors contains the three momentum columns and one odd column. Two such minors with the same odd column have zero product by exterior parity, so every odd column occurs exactly once. To obtain the product multiplied by $F_a$, replace $p_a$ inside the height-four minor containing $X_a$ by a second $X_a$. Divide by two with the ordering sign. The derivative $p_a\cdot\partial_{X_a}$ restores the product: the two contributions agree because both column alternation and the ordering of odd entries change sign. Every other term gives a repeated momentum. The three quadratics span the binary degree two, so the entire possible class is a boundary.

## The two-derivative test

The only profile is in $B$, with $q_c=2$. It is a single twice-differentiated $D$. The counts in the [log](derivative.log) give
$$
 \begin{gathered}
 b=j=0,\quad k_2=k_3=1,\quad H=0,\quad n=2,\quad y=5,\quad V=2,\\
 \lambda=(2,2,0,0,0,0,0),\quad \gamma=(0,0),\quad
 \alpha=(4,4,2,2,2).
 \end{gathered}
$$
Here the only active mark is the square of the commuting $3,\tau$ column. Its spatial type with all spectators must be $\mu=(7,7,7,5,5)$. For each spectator type $\sigma$ the difference $\mu/\sigma$ is a horizontal two-strip. In particular $\sigma_1\ge\mu_2=7$, so the highest spectator coefficient is a quadratic in directions other than the first.

The [first marked differential](../eleven-scalar/#the-first-differential) exchanges the equal fifth and sixth paired rows. Its spatial Pieri component wedges direction one with no lower terms. The colour projection from $\gamma=0$ is ordinary multiplication, with the nonzero alternating combination of the two remaining labels. It retains the two-label singlet. In the coefficients of the $1,3$ and $2,3$ doubletons with spatial pairs $(1,j)$ it detects each partial derivative of the quadratic in direction $j>1$. These derivatives cannot all vanish. No other surviving component can cancel them. This finishes the two-derivative case.

Run
~~~sh
python3 -IB derivative.py | cmp - derivative.log
~~~
