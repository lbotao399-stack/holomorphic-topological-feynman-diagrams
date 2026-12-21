# Recovering the bulk cubic from a single M2 line

Use the [defining oscillator](oscillators.md) with commutator $\beta=\epsilon_2$ at generic parameters. On a plane exponential of momentum $p$ and colour $X$ the line letter is the Weyl exponential with matrix
$$
 R(X)=\pi X+\frac e\beta\frac{\operatorname{tr}(X)}K1 .
$$
The factor on the identity follows from the physical scalar mode $e\,t$. For ordered momenta $k_i$ the Weyl product contributes
$$
 \exp\left(\frac\beta2\sum_{\substack{i<j\\\text{ordered probes}}}[k_i,k_j]\right)
$$
times the exponential of the total momentum. In [the two-ghost relation](ordered.md) this last exponential is common. Write $J_d(X,Y)$ for the coefficient of $[p,q]^d$ in the trace dual of the bulk cubic on the inputs $X,Y$ at $p,q$. Then at each $d$ the commutator contributes
$$
 \frac{\beta^d}{2^d d!}
 \left(R(X)R(Y)-(-1)^d R(Y)R(X)\right).
$$
Every graph with $h\ge1$ already has $[p,q]^h$ from the two complete current blocks. Thus it only needs $J_j$ with $j\le d-h$. Applying $R^{-1}$ to the sum gives $J_d$. This is a triangular reconstruction of the selected cubic from ordered heat integrals. It uses the existence and polynomial regularity of the [bulk solution](bulk.md). The formulas below also test it directly without the three-input Stokes argument.

## Triangle

Take $X,Y$ traceless. Put $H,H'$ on the probes of the [triangle](ordered.md#common-form-and-signs), and contract against $R(H^\vee),R(H'^\vee)$ in both orders. The superscript denotes the trace-dual matrix unit in the sum over matrix units. Write $F_0$ for the uncorrected trace and $F_1$ for the sum of the traces with one derivative vertex before its area,
$$
 \begin{aligned}
 F_0&=\operatorname{tr}([H,X][Y,H']),\\
 F_1&=\operatorname{tr}\left(J_1(H,X)[Y,H']+[H,X]J_1(Y,H')\right),\\
 J_1(H,X)&=\alpha\{H,X\}
 +\frac{e-2\alpha}{K}\big(\operatorname{tr}(H)X+\operatorname{tr}(HX)1\big).
 \end{aligned}
$$
Here braces are the anticommutator. With $X$ replaced by $1$ use $J_1(H,1)=eH$ and $[H,1]=0$. On the unit triangle of pendant fractions $u,v$, each of $u,v,1-u-v$ integrates to $1/6$, and any product of two distinct ones to $1/24$. The Weyl exponent in the two orders is $\pm\beta(1-u-v)[p,q]/2$. For a matrix $Z$, the trace contractions use
$$
 \sum_{\substack{H\\\text{matrix units}}}H Z H^\vee=\operatorname{tr}(Z)1,\qquad
 \sum_{\substack{H\\\text{matrix units}}}\operatorname{tr}(HZ)H^\vee=Z .
$$
For example $F_0$ contracted with the difference of the two orders is $K[X,Y]$. For $F_1$ with the sum it is $(2K\alpha+2\epsilon_1)[X,Y]$, using $(e^2/\beta-2\alpha)/K=\epsilon_1/2$. The resulting coefficients of the triangle in $R(J_d)$ are

| Inputs | $d$ | Coefficient |
|---|---:|---|
| $X,Y$ | 2 | $\frac{\epsilon_1}{12}(K\beta/2+2K\alpha+2\epsilon_1)[X,Y]$ |
| $1,Y$ | 3 | $\frac{\epsilon_1e}{48}(K\beta+2K\alpha+2\epsilon_1)Y$ |
| $1,1$ | 3 | $\frac{\epsilon_1e^2}{24}(K+\epsilon_1/\beta)1$ |

In the last row only the two derivative vertices contribute. The trace contraction is $K-1/K+(e/\beta)^2/K$. This term detects the rescaling of the identity even when both exterior colours are scalar.

## Square and tree

At two cycles the [square and tree](../../sugra-11d-qme/curvature-coupling/fourth-order/planar-bracket/endpoint.md#heat-integral-and-signs) use $J_0$ everywhere for $X,Y$ at $d=2$. For $1,Y$ at $d=3$ insert $J_1$ at the first ghost only, and remove the common $e$. With two scalar inputs at $d=3$ no such graph can contribute. The two ghosts must meet distinct vertices since a common vertex would give only one effective source in the current blocks. The same scalar count excludes $h\ge3$ in both cubic tests.

For the square label the first two paths by matrix units $A,B$. The third path passes through the probes. On the $(1,3,2)$ paths with $X,Y$ in that order the colour product is
$$
 [A^\vee,B^\vee][A,[X,[Y,B]]]
$$
summed over both matrix units. The reversed placement exchanges $X,Y$. For the mixed test all three placements give the same $[A^\vee,B^\vee][A,[Y,B]]$. The scalar measures, with the [area on the first ghost](../../sugra-11d-qme/curvature-coupling/fourth-order/planar-bracket/endpoint.md#the-square) included only in the mixed column, give

| Paths and placement | Two traceless | One scalar |
|---|---:|---:|
| $(1,3,2)$ forward | $1/240$ | $23/20160$ |
| $(1,3,2)$ reversed | $-1/240$ | $23/20160$ |
| $(2,2,2)$ | $0$ | $-1/5040$ |

Thus the two square totals after colour contraction are $K^2[X,Y]/240$ and $K^2Y/480$.

The [tree](../../sugra-11d-qme/curvature-coupling/fourth-order/planar-bracket/endpoint.md#the-tree) has three probe matrices in path order,
$$
 [A^\vee,X],\quad [B^\vee,Y],\quad [A,B].
$$
For the mixed test replace the first by $A^\vee$. Its scalar part vanishes against $[A,B]$. Multiply in decreasing time order. In each row the moment is for **one** order and the colour coefficient includes both outer orders, with $[X,Y]$ or $Y$ stripped.

| Middle path | Moment | Colour | Mixed moment | Mixed colour |
|---|---:|---:|---:|---:|
| first | $1/160$ | $-2$ | $-13/10080$ | $-2K^2$ |
| second | $1/160$ | $-2$ | $-1/1120$ | $0$ |
| third | $1/120$ | $-K^2-2$ | $-13/10080$ | $2K^2$ |

Thus the mixed trees cancel, while the traceless square and tree sum is
$$
 \frac{K^2}{240}-\frac{K^2+5}{120}=-\frac{K^2+10}{240}.
$$

## Bulk coefficients

Use $4\alpha=2\beta+K\epsilon_1$ and $e^2=\beta(\beta+K\epsilon_1)$. The quadratic coefficient is
$$
 \begin{aligned}
 J_2(X,Y)&=\left(\frac{\beta^2}{8}
 +\frac{\epsilon_1}{12}(K\beta/2+2K\alpha+2\epsilon_1)
 -\frac{K^2+10}{240}\epsilon_1^2\right)[X,Y]\\
 &=\left(\frac{e^2}8+\frac{3K^2+10}{80}\epsilon_1^2\right)[X,Y].
 \end{aligned}
$$
For the cubic,
$$
 \begin{aligned}
 J_3(1,Y)&=e\left(\frac{\beta^2}{24}
 +\frac{\epsilon_1}{48}(K\beta+2K\alpha+2\epsilon_1)
 +\frac{K^2\epsilon_1^2}{480}\right)Y\\
 &=\frac e3\left(\frac{e^2}8+\frac{3K^2+10}{80}\epsilon_1^2\right)Y,\\
 J_3(1,1)&=\frac{\beta}{e}
 \left(\frac{e^2\beta}{24}+\frac{\epsilon_1 e^2}{24}
              (K+\epsilon_1/\beta)\right)1
 =\frac{e(e^2+\epsilon_1^2)}{24}1 .
 \end{aligned}
$$
Subtract the mixed coefficient from the scalar one and divide by $K^2$. This gives the [projected triple trace](projection.md) directly,
$$
 z'=-\frac{e\epsilon_1^2}{80}=-\frac{e\hbar^2}{1280\pi^4}.
$$
These identities are polynomial after cancellation, including at either $e=0$ limit. The mixed calculation uses $K\ge2$. The two-scalar calculation includes $K=1$.

The [replay](colours.py) sums the component signs, integrates the beta and angle moments and reduces open and closed trace words at symbolic rank. Run `python3 -IB colours.py | cmp - colours.log` with python-flint and SymPy. The [output](colours.log) includes five nonzero sign, omission and normalization controls.
