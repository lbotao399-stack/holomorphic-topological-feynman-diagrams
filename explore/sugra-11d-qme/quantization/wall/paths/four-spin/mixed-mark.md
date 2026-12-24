# Four vectors and the crossed triple pair

At four vectors take the [two differentiated triples](four-vectors.md)
with four spectator two-forms $D$. Use the skew pairing of the
[oriented hexagon](../oriented.md#the-two-tangent-operators).
Write the term as
$$
              C=\tfrac12\int\langle Q,k Q\rangle\,\Omega,
             \qquad Q=[\Psi,\Psi]/2,\qquad k^\dagger=k .
$$
Here $k$ is a differential operator on adjoint scalars. Each side
uses the map $Q\mapsto[Q,F,F,F]_4$, with $F=\partial A$. Move all
derivatives off the first $Q$ by formal adjoint and include the
prescribed Hessian factors in $k$. Polarization gives this formula
for every distribution of derivatives on the two **whole** products.
Each of the two adjoint labels in $k$ is therefore a symmetric skew
triple, with any derivatives on the triple retained. The four old
metric currents are part of its coefficient. At four vectors the
gauge differential of $k$ is the operator commutator with
$\operatorname{ad}(A)$. This is equivariance of the two maps,
including the product rule for their derivatives.

Let $G$ take four spinors to two, and $B$ two to zero, in the first
contact. There is a two-spinor cochain $J$ at four vectors for which
$$
    G(C)(4)=d_g^{\rm spin}J
         \pmod{\text{intact cyclic degree four},\ 2a+m+l<15},
                           \qquad \pi_{10}BJ=0 .
$$
Here $a$ counts cycles, $2m$ is Clifford degree and $l$ the relative
spinor order. In addition $2a+m\le14$ on $J$ and $d_XJ$.

## One oriented mixed mark

At this vector count the unmarked tangent has diagonal blocks
$R=\operatorname{ad}(A)$ and $R_S=\rho(A)$ and off-diagonal
blocks $b,c$. These are the derivative of $Q$ in the spinor and
the derivative of $\rho(A)\Psi$ in the skew variable respectively,
with variations written on the right. In particular $cY=-\rho(Y)\Psi$
for an even skew test $Y$, by the [left-gradient
convention](../coupled-nine/secondary.md#the-sourced-coefficient).
The spinor Hessian of $C$ is
$$
                           c k b-\rho(kQ).
$$
The first term crosses between the two bilinears and the second
contracts inside one.

Write
$$
       R_0=\begin{pmatrix}R&0\\0&R_S\end{pmatrix},\quad
       L=\begin{pmatrix}0&b\\c&0\end{pmatrix},\quad
       \mathscr R=R_0+L,\quad M=\begin{pmatrix}0&-k b\\0&0\end{pmatrix}.
$$
Use the two-spinor component of the oriented derivative
$J=\mathcal W'_{\mathscr R}(M)$. This extension does not require a
skew-adjoint mark. With the abelian-spinor gauge differential,
equivariance gives $d_g^{\rm spin} L=[R_0,L]$. Thus
$$
       d_g^{\rm spin}M-[\mathscr R,M]
                   =-(LM+ML)=\begin{pmatrix}kbc&0\\0&ckb\end{pmatrix}.
$$
Take the first variation of the [oriented
identity](../oriented.md#several-marked-vertices) in the direction $M$.
The curvature of $\mathscr R$ is $-L^2$, already of spinor degree
two. Together with $M$ it cannot enter the output on two spinors.
Consequently
$$
    d_g^{\rm spin}J=\mathcal W'_R(kbc)+\mathcal W'_{R_S}(ckb),
    \qquad
    G(C)(4)-d_g^{\rm spin}J
               =-\mathcal W'_R(kbc)-\mathcal W'_{R_S}(\rho(kQ)).
$$
Both derivatives use the same normalization and the formal scalar
spin trace, including the original numerical weight of the marked
Hessian.

## The two remainders

The product $bc$ is the adjoint action of the whole $Q$ with the
tangent sign, by equivariance of the bracket. In the skew trace
the remaining actions are commutators. Thus the two adjoint labels
of $k$ lie on a single chain, with a commutator by $Q$ inserted.
Move all derivatives off $Q$. This gives one path, $l=0$, and
only the four old cycles, hence $2a+m+l=9$.

In the other term one label of $k$ is paired with the external $Q$.
Again move all derivatives off the latter. This gives $m=1$,
$l=0$. The first spinor trace has the other label and five
additional skew actions. It yields at most three new cycles.
Below three one has $2a+m+l\le13$. At three each cycle is a pair,
so the triple label is paired with just one new skew letter.
Cyclicity makes this a symmetric fourth trace. The assertion
survives every derivative of the labelled triple by the product
rule, since no letter inside that triple was cut. The resulting
cycle has cyclic Lie degree four.

## The next hexagon

The primitive has one ordinary off-diagonal insertion in addition
to $M$. Together with the two adjoint labels this leaves at most
four ordinary gauge actions. Each commutator along the skew segment
can be expanded on the same two index lines. In the open Clifford
product a new cycle needs at least two of these six matrix letters
and an open path at least one. No letter inside a labelled triple
is cut. Hence
$$
                    2a+m\le 8+2+4=14 .
$$
This count allows arbitrary spinor derivatives. Neither transport
nor taking the negative formal transpose can increase it. The next
hexagon has at most five further skew actions, so the total number
of cycles is at most $\lfloor(14+5)/2\rfloor=9$. This proves the
claimed cochain vanishing. The induced term $d_X J$ in the next
vector equation still has the bound $2a+m\le14$.

## A triple with a quintuple

For $B_3 B_5$ with three old $D$'s, in the [same four-vector
coefficient](one-mark-descent.md#other-four-vector-coefficients), take
the off-diagonal bilinear form and its formal adjoint in the two
slots of $k$. Each label is still one skew matrix since the fifth
power is symmetrized and odd. The two remainders have respectively
$$
                  2a+m+l=7,\qquad 2a+m+l\le13.
$$
The primitive and its transport satisfy $2a+m\le6+2+4=12$.
These inequalities also hold with fewer old $D$'s when there is
no other spectator. In particular both products with no fourth
trace at four vectors are accounted for, and an intact fourth
trace in an old coefficient is never cut by $G$ or by $B$.

The [exact sign test](mixed-mark.py) checks the crossed and diagonal
Hessians on the adjoint of two commuting copies of $\mathfrak{so}_3$.
The operator identities and the letter bounds are checked separately,
with noncommuting words for the operators.
~~~sh
python3 -IB mixed-mark.py | cmp - mixed-mark.log
~~~
