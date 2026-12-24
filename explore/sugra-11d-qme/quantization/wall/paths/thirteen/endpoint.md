# A projected sixth equation suffices in the evaluation kernel

Let $K$ be the pure orthogonal evaluation kernel and
$\pi=\pi_{13}$ the projection onto thirteen cyclic factors
of Lie degree two. Use determinant thirteen, total degree
thirty-one and $65+h$ derivatives at vector count $h$.
There is a weaker outgoing test than in the
[full pure comparison](README.md):
$$
 \boxed{\quad
 R\in K,\qquad dR=0\quad(h\le5),\qquad
                     d_X\pi R_5=0
 \quad\Longrightarrow\quad
              \pi R=dC\quad(h\le5).
 \quad}                                                          \tag{1}
$$
No unprojected sixth datum of $R$ is needed. Here $C$ can
be taken as the projection of a cochain in $K$. There is
no assertion that the unprojected fifth error vanishes.

## Proof

First remove through four by boundaries in $K$. In the
[proof with two copies](README.md#closing-at-six-vectors)
truncate the augmentation and all total cochains after
five. At second-copy count $c$ the four-vector equation
on gauge classes still reads
$$
                    d_X[B]=-\partial_c[P].
$$
It uses just the fifth row. Its right side is transport
closed in the point image of $\partial_c$ by $d_X^2=0$
on the gauge group and the same injection of that image
after integration with six vector arguments. This injection
is a statement about the coefficient modules and uses no
sixth equation on $R$. The preceding rows need at most
four. Thus each of the previous removals through four is
valid here. In particular after subtracting the **full**
boundaries through five we have a fifth gauge cycle $T_5$
in $K$ with $d_X\pi T_5=0$. The outgoing condition is
preserved since the projection commutes with both differentials
and a projected degree-thirty cochain at five has only
twenty-five skew letters.

At a point take the gauge-cohomology image
$$
       I=\operatorname{im}\!\left(
       H^{26}(K)\xrightarrow{\ \pi\ }
            H^{26}(\pi\,\text{formal pure cochains})\right).
$$
The target has exactly thirteen closed two-form jets in
each product, without any gauge boundaries in this degree.
Both the image and the kernel of this map are preserved by
translations and the auxiliary projective operators. Indeed
the projection acts on colours, commuting with every scalar
jet operation. The [translation comparison](README.md#closing-at-six-vectors)
on $H^{26}(K)$ uses precisely this degree and the projective
splitting. On the target the same estimate follows on the
pure gauge cycles with twenty-six positive inputs. Thus the
image splits over translations on both sides. Its inclusion
stays injective with six spectators, and its generators are
a linear subquotient of the translation generators of
$H^{26}(K)$.

The five-vector calculation for that gauge group is zero
already with **all** currents passive, including the possible
linear Lie algebra classes. Hence the same generator-degree
filtration gives zero fifth transport cohomology on $I$.
Now $\pi T_5$ is closed in this image. Lift its transport
primitive to a gauge cycle $T_4$ of $K$ through the split
surjection. Then $\pi T_5=d_X\pi T_4$ as cochains, by the
absence of gauge boundaries. This proves (1).

## An incoming four-spinor term at six

For the new spinor kernel $K_S$ and the constrained paired
kernel use the hypotheses of the [two-spinor comparison](../spin-twelve/).
In particular the paired gauge cycle $D_6$ has effective
degree seventeen and the point comparison there applies.
Suppose
$$
 \begin{aligned}
 R\in K,\qquad E\in K_S,\qquad
 dR&=-BE &&(h\le5),\\
 d_X\pi R_5&=-\pi(BE)_6,\\
 d_SE&=0 &&(h\le5),\\
 (d_SE)_6&=-G_0D_6,\qquad \mathbb D_gD_6=0 .
 \end{aligned}                                                     \tag{2}
$$
Then one can take $Y\in K_S$ such that
$$
             \pi(R-BY)=dC\qquad(h\le5).
 \tag{3}
$$
The spinor boundary can be taken with the simultaneous
paired changes of that comparison. For $D_6=0$ no
paired change is needed.

Indeed the two-spinor result supplies $Y,C_5$ with
$$
 E'=E-d_SY-G C_5=0\quad(h\le5),\qquad
         (d_SE')_6=-G_0D'_6 ,
$$
where $D'_6=D_6-d_X C_5$ is still gauge closed. Both
$G_0 C_5$ and $G_1 C_5$ are included. By $BG=0$ and
$dB=-Bd_S$, the cochain $R'=R-BY$ is closed through
five and satisfies $d_X\pi R'_5=-\pi B_0 E'_6$.

The last expression is zero **as a cochain**. In fact
in the ambient quotient at threshold twenty-one take
the [operator $J$](jacobi-triple.md#one-more-ambient-gauge-degree)
on the first component alone. Then
$E'_6+J_0D'_6$ is a gauge cycle at degree twenty-one,
hence a boundary. Its $\pi B_0$ image is zero by skew
count. The remaining term also vanishes by
[the degree-seventeen identity](inflow.md#the-universal-operators)
$$
             \pi B_0 J_0D'_6=-Z_0\mathbb D_g D'_6=0 .
$$
Thus (1) proves (3). No vanishing on an image of the
twenty-two-letter spinor gauge group at five is required.
The projected endpoint after the spinor change uses the
pure image alone. In particular the last calculation also
works for any augmented incoming gauge cycle at seventeen
if the reduction of $E$ through five in the kernel has been
proved for it.

## The actual inhomogeneous equation

Take a lift $W$ of the full pure wall source as in the
[actual equation](actual.md#the-inhomogeneous-error).
The following smaller system in the pure kernel suffices
to compute the physical projection:
$$
         C\in K^{31},\qquad
         dC=dW\quad(h\le5),\qquad
         d_X\pi C_5=d_X\pi W_5 .                                 \tag{4}
$$
It uses no sixth cochain of $C$ or $W$. In fact the actual
error $R_{\rm err}$ solves (4), by the closed bulk star and
$\pi d_g W_6=0$. Apply (1) to $R_{\rm err}-C$ for any
other solution. This gives
$$
         [R_{13,5}] (F^{13})=-[\pi(W-C)] (F^{13}),
$$
independent of all choices in (4). Here $F$ denotes the
bulk closed two-form in the [free-current comparison](../../projection.md#returning-to-the-bulk).
The last equation of (4) still matters. Merely imposing
the first five-vector gauge equation would not prove the
conclusion.

Equivalently first take any solution $C^0$ of the full
differential equation through five alone. Its residual
outgoing projection
$$
                    d_X\pi(W_5-C^0_5)
$$
is a transport boundary in $I$ after integration. Indeed
$R_{\rm err}-C^0$ is closed through five. Remove its lower
counts in $K$ as in the first part of the proof. Its fifth
gauge cycle projects to $I$ and has exactly this derivative.
One can solve in $I$ for a primitive at five and lift it
to a gauge cycle of $K$ at five, obtaining (4). This
establishes existence from the actual equation without
using the unknown bulk or thirteenth wall cochain in the
linear system. It does not set the source $C^0$ to zero.

The [replay](endpoint.py) checks the lower truncation,
the zero-projection counts and both signs of the paired
change.

~~~sh
python3 -IB endpoint.py | cmp - endpoint.log
~~~
