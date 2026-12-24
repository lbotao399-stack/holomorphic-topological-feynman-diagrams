# A free six-spinor antecedent through five vectors

Keep $P,Z,C$ at determinant nine in the [ordinary representative](matching.md) after [removing the single marks](one-mark-descent.md). Write $F=\partial A$, $Q=[\Psi,\Psi]/2$ for the skew first jet and spin bracket, and
$$
       B_j=[Q,F,\ldots,F]_{j+1},\qquad
       E_j=[Q,Q,F,\ldots,F]_{j+2},
$$
with $j$ copies of $F$ and the [symmetrized traces](five-source.md). The old metric current is $D$ and its spin metric partner is obtained by the [metric completion](all-source.md#the-input-after-metric-completion). Denote replacement of $i$ old metric slots, summed over the choices, by a superscript $(i)$. Use
$$
 Z'=Z-P^{(1)},\qquad C'=C-P^{(2)}-(Z')^{(1)},\qquad
                          \delta=\beta-\beta_D .
$$
Here $\beta$ replaces one skew ghost by $Q$, $\beta_D$ acts only on the old metric currents. Let $d_S$ include both abelian spinor gauge action and vector transport $d_X$.

**There is an ordinary expression $Y_*$ on six spinors with $d_S Y_*=-\beta C$ through five vectors before imposing spin Jacobi.** In addition to the three metric completions it needs only three-vector terms on the following products, allowing all jets of the whole marks and of $D$.
$$
\begin{array}{c|c}
\text{marks}&\text{old two-forms}\\\hline
 E_2 B_3&4\\
 E_2 B_5&3\\
 E_4 B_3&3
\end{array}
$$
This constructs a particular antecedent for the source. It does not replace the actual ninth six-spinor coefficient by an arbitrary solution of its differential equation.

## The source on free coefficients

On invariant marks use the [free variation](four-vectors.md#the-source-is-closed-before-colour-evaluation), in particular
$$
                     \delta B_j=\frac j2\partial E_{j-1}.
$$
Extending to $E_j$ gives $\delta E_j=(j/3)\partial[Q,Q,Q,F,\ldots,F]_{j+2}$ with $j-1$ copies of $F$. Indeed $\partial F=0$, and the three even entries give equal derivatives. Thus $\delta^2$ vanishes on the old fourth trace and the two single marks by $\partial^2=0$. It anticommutes with transport by naturality.

The remaining $C'(4)$ uses the two products $B_3 B_3$ and $B_3 B_5$ with four and three old two-forms, respectively, including order zero. Lower nonmetric terms are absent and $C'(5)=0$. Thus $\delta C'(4)$ lies on the three free products in the table. Its transport derivative is
$$
                d_X\delta C'(4)=-\delta d_X C'(4)=\delta^2 Z'_5=0 .
$$
These are identities before evaluating the marks on spinors. In particular derivatives transferred to either factor by parts have not been suppressed.

## Transport on two unconstrained marked forms

For each row replace $E_e,B_b$ by independent unrestricted forms of degrees $e,b$ and retain the $s$ closed two-forms. Take the integrated coefficient of determinant exponent nine on positive vector jets. Its transport cohomology at four vectors vanishes.

In fact eliminate the whole momentum of $E_e$ by parts. The undifferentiated vector action is a total derivative by divergence freeness, so the vector algebra fixes the point. Filter by the Taylor order $k$ of $B_b$. Nonlinear vector fields decrease $k$ on this slot. The passive coefficient at fixed $k$, with $L$ the space of first derivative symbols, is
$$
        \operatorname{Sym}^k L\otimes\Lambda^e L\otimes\Lambda^b L.
$$
Use the ordinary Jacobian action on this coefficient and retain the full nonlinear action on the old two-forms. For each highest type $\mu$ of the passive coefficient take the target
$$
                    \tau=(9-\mu_5,\ldots,9-\mu_1)
$$
on the vector and current complex. There are at most four upper vector indices at middle degree, and the other slots have nonnegative type. Hence $\mu_1\le13$ and $k\le13$. Adding the two vertical strips gives 145 distinct pairs $(s,\tau)$.

Use the [passive calculation](passive.md#consequence-for-nonlinear-coefficients) on the remaining current complex. At relative degree four it suffices to test the first differential on the quadratic rows at degrees three through five. A positive linear cohomology class can contribute only its degree-three generator times the relative degree-one calculation, again on quadratic rows by generation. In [labelled current notation](labelled/#the-quadratic-complex) set
$$
 T_m=\ker(\operatorname{Sym}^m L\otimes L\to\operatorname{Sym}^{m+1}L),\qquad m\ge1 .
$$
For $K_i^*$ the quadratic quotient the terms tested are
$$
       K_i^*\otimes T_{m_1}\otimes\cdots\otimes T_{m_s},
       \qquad i+s+\sum_{\substack{1\le j\le s\\\mathrm{current\ labels}}}m_j=|\tau|.
$$
The action on one $T_m$ lowers $m$ by one, multiplying its quadratic vector factor into $K_i^*$. The [successive calculation](../../../odd/sextic/#taking-the-labels-successively) takes the corresponding cohomology for each label in turn. At degree four apply also the [separate quotient at two constant labels](labelled/#two-constant-currents), using symmetry on those two slots. All other labels may remain distinguished. Each old polarization is interchangeable at the end by averaging.

The [rank calculation](six-source.py) gives the following [transcript](six-source.log), counting intermediate and final multiplicities together.
$$
\begin{array}{c|r|r|r|r|r}
 \text{relative degree and branch}&\text{blocks}&
 \text{middle}&\text{incoming}&\text{outgoing}&\text{intermediate}\\\hline
 1&66&78&6&72&0\\
 4,\ \text{kernel}&2603&72401&8319&63826&256\\
 4,\ \text{symmetric quotient}&14&22&0&22&0
\end{array}
$$
The two intermediate dimensions $254,2$ occur on the first label at $m_1=1,2$. In the kernel all remaining classes disappear at the second label. In the symmetric quotient three relevant coordinates on the constant pair remain before the next label. The third label exhausts them, including every target with exactly three old forms. The reduction to the test fields is the same as in the [quadratic calculation](labelled/#ranks), with all passive types fixed first. Only vanishing for the original quadratic complex after taking symmetry is needed. This proves the transport assertion, including the finite filtration by $k$.

## Restoring the metric slots

Choose a primitive $Y'_3$ on these free products with
$$
                d_XY'_3=-\delta C'(4).
$$
Evaluate all marks by their original products. The abelian-spinor gauge action annihilates each whole marked trace, by the first-jet formula and simultaneous covariance. Set
$$
        Y_*=P^{(3)}+(Z')^{(2)}+(C')^{(1)}+Y'_3 .
$$
The gauge action on a replaced metric slot cancels the bracket variation of the old slot. Summing the choices gives $-\beta_D$ on the preceding replacement count. The operation $\delta$ acts on disjoint slots and commutes with replacement. Transport acts on both metric currents by the ordinary Lie derivative. Using $d_X P=0$, $d_X Z'=-\delta P$ and $d_X C'=-\delta Z'$ on the free equations yields
$$
         d_S Y_*+\beta C=d_X Y'_3+\delta C'=0
                                      \qquad(h\le5).
$$
For the [six-to-four contraction](six-contact.md), the ordinary paired expansion of $R(Y_*)$ therefore satisfies $d_S R(Y_*)=R(\beta C)$ in these counts, as well as $G R(Y_*)=0$. Both comparisons use all placements. The actual difference $Y-Y_*$ is $d_S$-closed through five. The paired exchange applies to this difference without assuming it has a closed formal lift.

~~~sh
python3 -IB six-source.py 1009 | cmp - six-source.log
python3 -IB six-source.py 1013 | cmp - six-source.log
~~~
