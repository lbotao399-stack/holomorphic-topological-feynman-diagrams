# Independent check of the one-pair abelian product

[Claim and primitive](../../physics/chiral/README.md). The test uses the matter vertex, pairing, ordered jets, source conversion, product and unary prefactors of [LLC](../../../sources/LLC_main.tex), respectively lines 1275–1281, 1565–1576, 1819–1832, 1869–1874, 3023–3040 and 3946–3953. The [calculation](operators.py) imports only the Python standard library. It acts by four local differential operators on a polynomial algebra tensored with an exterior algebra.

## The four triangle terms

For a fixed species $i=+,-$ of charge $q_i=1,-1$, the interaction is $-ig q_i c\gamma_i\beta^i$. With left derivatives the tree terms are

$$
\begin{aligned}
Q_0\gamma_i&=-ig q_i c\gamma_i,&
Q_0\beta^i&=ig q_i c\beta^i,\\
Q_0b&=-ig(\gamma_+\beta^+-\gamma_-\beta^-),&
Q_0c&=0 .
\end{aligned}
$$

At the triangle choose the endpoint whose $\beta$ is used internally as the first endpoint. The second endpoint supplies the internal $\gamma$ of the same species. For letters $X,Y$ contracted at the insertion, let $D,E$ be their strings of holomorphic derivatives. In each row act on the insertion by $\partial_L/\partial(\partial^D X)$ after $\partial_L/\partial(\partial^E Y)$. Here the superscripts $D,E$ denote successive derivatives, with the two dotted components counted separately.

| $X$ | $Y$ | First survivor | Second survivor | Wick signs in the two orientations |
|---|---|---|---|---|
| $\beta^i$ | $\gamma_i$ | $c$ | $c$ | $+,+$ |
| $\beta^i$ | $b$ | $c$ | $\beta^i$ | $+,+$ |
| $b$ | $\gamma_i$ | $\gamma_i$ | $c$ | $-,-$ |
| $b$ | $b$ | $\gamma_i$ | $\beta^i$ | $-,-$ |

For example, the first orientation in the top row removes the odd letters $\beta_2,\beta_{\rm input},\beta_1$ from $c_1\beta_1 c_2\beta_2\beta_{\rm input}$ in that order. The left signs are $-,-,-$, and the three matter pairings contribute $-,-,-$. In the reverse orientation the area determinant reverses and the two survivors return to endpoint order with their Koszul sign. [Both orders](operators.log) are included. The overall scalar per orientation is

$$
-\frac{1}{2!(8\pi^2)}\,(-igq_i)^2
\left(-\frac12\right)^2\int_{\Delta^2}dr_1dr_2
=-\frac{(ig)^2}{128\pi^2}.
$$

For the jet factors write $r_3=1-r_1-r_2$. The physical derivative at the head of an edge supplies $+2\partial_z$, which on the exponential gives $-2y$. Replacing $\lambda$ by $-\partial/2$ yields the two operators on the ordered survivors

$$
r_2(\partial_1+\partial_2)+r_3\partial_1,\qquad
r_1(\partial_1+\partial_2)+r_3\partial_2 .
$$

Here the subscripts $1,2$ label endpoints. Apply the operators in the indicated dotted directions to the area
$(\partial_{+\dot a}U)(\partial_+{}^{\dot a}V)$ of the two survivors $U,V$, leaving the rest of the insertion untouched. Choosing $a$ common derivatives among the $D$ positions and $b$ among the $E$ positions gives the weight per choice

$$
2\int_{\Delta^2}r_2^a r_1^b r_3^{|D|+|E|-a-b}\,dr_1dr_2
=\frac{2a!b!(|D|+|E|-a-b)!}{(|D|+|E|+2)!}.
$$

The factor two divides out the area already included in the prefactor. This yields the [barycentric implementation](operators.py) without iterating over graphs.

## Product and boundary test

For $A=\gamma_+\gamma_-$, $B=\beta^+\beta^-$, the one-loop product has a single matter vertex. The $\beta$ derivative at that vertex crosses one ghost. The derivative on $B$ crosses two odd letters at the vertex. The two inverse matter pairings have product $+1$. The scalar integral and vertex then give

$$
\begin{aligned}
[\hbar]\,(A\star B)&=
-\frac{ig}{64\pi^2}(\partial_{+\dot a}c)
\left[(\partial_+{}^{\dot a}\gamma_+)\beta^+
+(\partial_+{}^{\dot a}\gamma_-)\beta^-\right],\\
Q_1(b\gamma_i\beta^i)&=-\frac{(ig)^2}{64\pi^2}
\left[b(\partial_{+\dot a}c)(\partial_+{}^{\dot a}c)
+(\partial_{+\dot a}c)\partial_+{}^{\dot a}(\gamma_i\beta^i)\right].
\end{aligned}
$$

The two-loop product kernel is symmetric in the two ghost waves, hence its substitution on one odd species vanishes. In the unary two-loop path the middle vertex must contract $c$ against $b$. The two endpoint ghosts receive the symmetric square of their determinant at zero displacement. This kills $Q_2(b\gamma_i\beta^i)$ and $Q_2X_0$. In higher unary orders the antifield count is negative.

Both $b\gamma_i\beta^i$ give $Q_0(b\gamma_i\beta^i)=-ig AB$. For the detector

$$
\ell=\tfrac12[b(\partial_{+\dot+}c)(\partial_{+\dot-}c)]
-\frac{ig\hbar}{64\pi^2}[AB]
$$

the first slot can be reached only by a bare one-loop input. A tree either leaves matter, creates matter or vanishes, and a higher loop adds too many derivatives. Both ghosts must survive, fixing the first row of the table and leaving $b$ as a spectator. For the second slot only $Q_0b$ can contribute, again with precisely the two stated inputs. Thus

$$
\ell(\mathbf QX)=0,\qquad
\ell(A\star B)=-\frac{ig\hbar}{64\pi^2}.
$$

The weight used by the [independent replay](operators.log) counts each matter letter and each derivative once, $b$ twice, and a bare ghost zero times. At weights $0,1,2,3,4$ respectively there are $1,2,9,38,127$ neutral relative monomials. Exactly two columns hit either detector slot. Both outputs are checked separately, together with the tree and one-loop closure of the representative obtained from each primitive.

## The coefficient in the next primitive

Use the five summands of $X_1$ in the [proposed order](../../physics/chiral/README.md#the-next-product-vanishes). In the table each column is the coefficient of the displayed monomial after extracting $(ig)^2/(64\pi^2)$ from $Q_1$. Write the component subscripts $1,2$ on a field for $\partial_{+\dot+},\partial_{+\dot-}$, respectively. Thus $c_{22}=\partial_{+\dot-}\partial_{+\dot-}c$ and $c_1c_2$ is in the indicated odd order.

| Summand | $\gamma_+\gamma_{-,1}c_1c_{22}$ | $\gamma_-\gamma_{+,1}c_1c_{22}$ | $\gamma_{-,1}\gamma_{+,2}c_1c_2$ |
|---:|---:|---:|---:|
| 1 | $-4/3$ | 0 | 2 |
| 2 | 4 | 0 | 8 |
| 3 | 0 | $-2$ | 4 |
| 4 | 0 | 2 | 0 |
| 5 | 2 | 0 | 0 |
| Total | $14/3$ | 0 | 14 |

The tensor appearing in $X_2$ before its coefficient is
$(\partial_{+\dot a}\partial_{+\dot b}\gamma_+)(\partial_+{}^{\dot a}\gamma_-)(\partial_+{}^{\dot b}c)$.
Applying $Q_0$ to it and extracting $ig$ gives

$$
\begin{aligned}
&\gamma_+\left[
 \gamma_{-,1}(c_1c_{22}-c_2c_{12})
+\gamma_{-,2}(c_2c_{11}-c_1c_{12})\right]\\
&\qquad+3(\gamma_{-,1}\gamma_{+,2}-\gamma_{-,2}\gamma_{+,1})c_1c_2 .
\end{aligned}
$$

The first column of the table multiplies the entire first line, the second its charge exchange, and the third the last parenthesized expression times $c_1c_2$. Every coefficient is checked, including all zero entries. Thus cancellation forces $-14/3$ for this tensor at fixed $X_1$. The remaining identities are

$$
\begin{aligned}
Q_0X_0&=-ig A^2B,\\
\frac{Q_0X_1}{64\pi^2}-\frac{Q_1X_0}{ig}&=[\hbar]\,(A^2\star B),\\
Q_1X_1+\frac{ig}{64\pi^2}Q_0X_2&=0 .
\end{aligned}
$$

The three $X_j$ have $2-j$ antifields. This excludes all higher orders. The bare $A^m$ and $B$ coefficients kill boundaries by the same derivative count and the $\gamma\beta$ pair in every nonzero bare relative tree image. Together with $\ell$, they separate $A^m,B,A\star B$ over $\mathbb C[[\hbar]]$. This checks the stated algebraic presentation for the generated subalgebra.

## Replay

[Two-factor primitive and arbitrary tensor power](tensor.md). Each command runs from this directory with Python 3.14.3, using the standard library only.

```sh
set -eo pipefail
python3 -B operators.py | cmp - operators.log
python3 -B tensor.py | cmp - tensor.log
python3 -B identities.py | cmp - identities.log
```

The executable tags `gp,gm,bp,bm` represent $\gamma_+,\gamma_-,\beta^+,\beta^-$. Two digits on a letter mean successive derivatives. No quotient by total derivatives is taken.
