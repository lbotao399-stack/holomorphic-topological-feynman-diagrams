# Spinor bracket on the actual five-vector input

Use the [six possible coefficients](multi-five.md). Write $A$ for the skew ghost, $F=\partial A$ for its spatial exterior derivative and $Q=[\Psi,\Psi]/2$ for the bracket of the odd spinor ghost, as in the [sourced calculation](../coupled-nine/secondary.md#the-sourced-coefficient). In this calculation $C_4$ denotes the fourth trace $[F,F,F,F]_4$. Brackets with a numerical subscript use the symmetrized vector trace of that degree, in the displayed ghost order with spatial exterior products. On four spinors use $C$ with a parenthesized vector count to avoid confusion with this trace.

At five vectors the [triple](../oriented.md#the-two-tangent-operators) is
$$
              Z=-4\int\omega\wedge[Q,F,F,F]_4 .
$$
Here $\omega$ is the two-form coefficient, odd in the vector ghosts. For the quintuple use
$$
              Z=\int\omega [Q,F,F,F,F,F]_6
$$
with $\omega$ its original scalar coefficient including its sign. Indeed the skew word paired with a spinor bilinear is a single skew matrix, the completely symmetrized product of the five first jets. Pairing it with $Q$ uses the sixth trace by cyclicity. The conversion from the spin matrix to the bracket uses the original invariant wall pairing.

## Variations on the spectator jets

The operation $\beta$ substitutes $Q$ for one $A$ by a left odd derivation. Its variations on $D=B(F\wedge F)/2$ and $C_4$ are
$$
         \beta D=B(\partial Q\wedge F),\qquad
         \beta C_4=4\partial[Q,F,F,F]_4 .
$$
In fact moving the variation to the first position passes as many odd ghosts as spatial one-forms. The two signs cancel. Write $\beta_D\omega$ and $\beta_4\omega$ for the corresponding left variations. On a jet of either current take the same jet of its displayed variation. In a product pass every preceding odd coefficient with a minus sign. Thus the formulas include derivatives on the two spinors and on every other letter of the varied current.

Let $C_D$ be the four-spinor part of the full metric completion of $Z$. For the gauge differential $d_g^{\rm spin}$ with abelian spinors one has
$$
                   d_g^{\rm spin} C_D=-\beta_D Z .
$$
Indeed the gauge derivative of the added spin metric current cancels $B(\partial Q\wedge F)$ by metric invariance. Its jet derivatives commute with this differential. The two marked traces are invariant under the common skew action, and the other first jets have zero positive splitting. This identity only concerns the gauge derivative. The vector derivative of $C_D$ must be kept at six vectors.

## The two explicit variations

On the triple,
$$
\begin{aligned}
 \beta Z
  &=-4\int(\beta_D\omega+\beta_4\omega)\wedge[Q,F,F,F]_4
               +12\int\omega\wedge[Q,\partial Q,F,F]_4\\
  &=-4\int(\beta_D\omega+\beta_4\omega)\wedge[Q,F,F,F]_4
               -6\int\partial\omega\wedge[Q,Q,F,F]_4 .
\end{aligned}
$$
On the quintuple,
$$
\begin{aligned}
 \beta Z
  &=\int(\beta_D\omega+\beta_4\omega)[Q,F,F,F,F,F]_6
                    -5\int\omega[Q,\partial Q,F,F,F,F]_6\\
  &=\int(\beta_D\omega+\beta_4\omega)[Q,F,F,F,F,F]_6
                   +\frac52\int\partial\omega\wedge[Q,Q,F,F,F,F]_6 .
\end{aligned}
$$
The sign in each first line uses the odd coefficient. For the second lines the derivative on the two equal even entries gives two equal terms since $\partial F=0$. Integration by parts has the same sign for the zero-form and the two-form.

## The gauge-page equation

With $d_X$ the vector transport differential, the [three preceding removals](three-vectors.md) give
$$
 d_g^{\rm spin}C(4)=0,\qquad
 d_X C(4)+d_g^{\rm spin}\big(C(5)-C_D\big)
              =-\big(\beta Z-\beta_D Z\big)_5 .
$$
Take gauge cohomology at the fixed five-vector degree on the right. For each row below the table lists the source representative, with its integral understood. The entries with $\beta_4\omega$ are present only if $r>0$. Here $s,r$ count $D,C_4$ before the substitution.
$$
\begin{array}{c|c|l}
 & (s,r) & d_X[C(4)] \\ \hline
 \text{triple}&(6,0),(4,1),(2,2),(0,3)&
 6\,\partial\omega\wedge[Q,Q,F,F]_4+
 4\,(\beta_4\omega)\wedge[Q,F,F,F]_4\\
 \text{quintuple}&(5,0),(3,1)&
 -\tfrac52\,\partial\omega\wedge[Q,Q,F,F,F,F]_6-
 (\beta_4\omega)[Q,F,F,F,F,F]_6
\end{array}
$$
Each explicit class is well-defined. In the abelian-spinor complex $Q$ is skew-covariant. The undifferentiated traces are gauge invariant, and so are the derivatives of $[Q,F,F,F]_4$. Thus both terms of each row are gauge closed separately. Each has fourteen positive skew arguments, four spinor arguments and five vector arguments. The marked trace with two $Q$ entries has respectively two and four skew letters. Varying one fourth trace instead leaves six and eight marked skew letters. The total derivative count is $50$ in all four cases. With $(s,r)=(6,0)$ this recovers precisely the $6\,\partial\omega$ source of the [doubleton equation](../coupled-nine/secondary.md). The displayed equality holds in the actual gauge group before any choice of lift or deletion of terms in the contact.
