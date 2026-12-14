# A finite-rank consequence of the separate loop estimates

Use the [seventh-order cubic](rank_seven.md) after division by the
specified trace and momentum factors. The sixth-order intervals enter
both its tree part and its highest power. With the new estimates,
$$
 \begin{aligned}
 k_7(N)&=-1/5040+d_2N^2+d_4N^4+d_6N^6,\\
 |d_2|&<39640,\qquad |d_4|<3907,\\
 10^{20}d_6&<-2564668495919732 .
 \end{aligned}
$$
In particular **the full seventh-order cubic and all six derivatives
are strictly negative at all real ranks $N\ge12343$**.

Use the same [horizontal and vertical source test](area_seven.md)
at $t=147/250$. The divisor is
$$
 1-t^7-(1-t)^7=\frac{237715580012547}{244140625000000}.
$$
The discrete input for a vertical orientation consists of coefficients
of $t^j(1-t)^{h-j}/(j!(h-j)!)$, split according to the directed path
test. It is independent of $t$. The colour coefficients also stay
unchanged. The [calculation](loop_seven.py) re-evaluates all the
volume polynomials and minima at the indicated argument. In the
tree product of orders 1 and 6 bound the absolute coefficients
at order six by
$$
 \frac1{720},\quad\frac{2058261}{1000},\quad
 \frac{245999}{1000},\quad\frac{11439944460796356}{10^{20}}
$$
in ascending rank power order. These follow from the
[conditional strand intervals](../paired-extra/strand_condition.json)
and [separate loop calculation](loop_split.md). The two other tree
products and all loop colour estimates involve orders at most five
and keep the previous coefficient bounds.

For each of the powers two and four add the tree estimate to
the three rows of the [receipt](loop_seven.json) multiplied by
$(2-t)^{7-h}$ at loop number $h=2,4,6$, and divide by the divisor.
This gives the exact upper bounds
$$
 \begin{aligned}
 |d_2|&\le
 \frac{211573811493444007626057908447}{5337475461137720300400000},\\
 |d_4|&\le
 \frac{1779447631328788379456468788093}{455464572683752132300800000}.
 \end{aligned}
$$
At $N=12343$ the rounded test yields
$$
 10^{20}(39640+3907N^2)-2564668495919732 N^4
             =-4009711075829436774326502132 .
$$
The normalized upper test decreases after division by $N^4$.
Using the unrounded fractions and the
[derivative tests](loop_split.md#consequences-at-finite-rank),
the respective sufficient thresholds for orders zero through six
are
$$
        12343,\quad 10078,\quad7807,\quad5520,\quad3187,\quad1,\quad1.
$$
These bounds do not determine either of the lower coefficient signs.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B loop_seven.py | cmp - loop_seven.json
~~~

Alternatively pass the two raw text tables from the previous volume
calculation with `--cached COLORS VOLUMES`. The program checks both
SHA-256 digests before use.
