# The two metric projections at determinant twelve

Keep the [common solution through nine field strengths](through-nine.md)
before the final bulk flows. At determinant twelve take the
[one- and three-vector corrections](../wall/twelve.md#all-lower-bulk-insertions).
Write $R_{12,h}$ for the resulting interior defect on $h$ vectors.
The remaining two tests for the physical eleven-form component
can be combined into **one** cohomology class.

## The two projected equations

Use the pure error $R_{\rm err}$ of the
[simultaneous lift](../wall/paths/four-spin/simultaneous-seven.md#the-two-evaluation-kernels).
Write $\widetilde H$ for the pure twelfth lift and $W$ for
the three pure contact terms there, after the
[joint changes](../wall/paths/four-spin/triple.md#the-two-transport-images-before-projection).
On the pure side $d$ consists of gauge splitting and transport.
With $\Phi$ the full substitution,
$$
 R_{\rm err}=d\widetilde H+W+\Phi(R_{12}),\qquad
                   (R_{\rm err})_{h\le6}=0.
$$
For the cyclic projection $\pi_j$ on $j$ Lie-degree-two factors
and no others, the last vector count at total degree twenty-nine
is $29-2j$. Hence the entire twelve-factor equation is exact
with its contact term retained:
$$
             d\pi_{12}\widetilde H+\pi_{12}W
                                   +\pi_{12}\Phi(R_{12})=0.
$$

At seven vectors use the
[projected triple](../wall/paths/four-spin/triple.md#the-projected-triple)
with two-spinor error $E_7$ and third component $D=-D_7$,
the negative of the current constrained residual.
Take the ambient gauge primitive $U$ of $E_7-J_0D$ there.
Here $J_0,Z_0$ are its two point operators and $B_0$ is the
two-to-zero contact without a new vector. The
[eighth equation](../wall/paths/four-spin/output-eight.md)
and the transport theorem give a six-vector metric coefficient
$L$ with
$$
       \pi_{11}((R_{\rm err})_7-B_0U)+Z_0D=d_X L .
$$
The metric coefficient at this count uses eleven closed currents,
so $d_g L=0$. Use the corrected projection of the contacts
$$
       \pi_{11}W-\pi_{11}B_0U+Z_0D
$$
with the last two terms only at seven. In this calculation
$D$ denotes the paired residual with the indicated sign. Below,
$D$ again denotes the metric current. Writing $\pi_{11}W$
for the corrected expression in the remaining equations gives
$$
        d(\pi_{11}\widetilde H-L)+\pi_{11}W
                                    +\pi_{11}\Phi(R_{12})=0 .
$$
In particular the spinor term and its paired correction travel
with the contact, while the transport primitive travels with
the pure lift. The projected equations suffice without a full
primitive of the unprojected seventh error.

## Extracting the two obstructions

The
[free-current comparison](../wall/projection.md#returning-to-the-bulk)
identifies their cohomology with vector transport $d_0$ on
$j$ free closed two-forms, including the constant jets. In
fact gauge cohomology is concentrated at skew count $2j$,
and the metric current gives a representative compatible
with transport. One may therefore remove all lower vector
counts by gauge boundaries before taking the top coefficient.

Use the [wall pairing and gravitational substitution](../wall/twelve.md#the-actual-identity-and-simultaneous-changes)
$$
          F\longmapsto t(D-G/2),\qquad
          G=\operatorname{tr}(\partial JX\wedge\partial JX).
$$
Here $F$ is the bulk field strength, $D$ the metric current
and $JX$ the vector Jacobian. In a symmetric polarization
$F^j$ denotes $j$ separate arguments. Putting $G$ into one
argument of such a polarization descends to cohomology. Indeed
$\partial G=0$ and $d_0 G=-\mathcal L_X G$ by the
[Jacobian formula](../wall/initial.md#order-one), since
commutators inside the trace cancel. This argument applies
to all derivatives and commutes with integration by parts.

Divide out $t^{25}$ and use $R_{12,1}=R_{12,3}=0$.
Under the current identification just described,
$$
\begin{aligned}
 [\pi_{12}W]\,(F^{12})&=-[R_{12,5}]\,(F^{12}),\\
 [\pi_{11}W]\,(F^{11})&=-[R_{12,7}]\,(F^{11})
                           +6[R_{12,5}]\,(F^{11},G).
\end{aligned}
$$
The second multiplier is $12/2$, from all choices of one
gravitational slot. Before the lower corrections the two
rows of the substitution, ordered by $w=11,12,13,14$ bulk
field strengths, are
$$
       (0,1,-13/2,91/4),\qquad
       (1,-6,39/2,-91/2).
$$
In particular
$$
 [R_{12,7}]\,(F^{11})=
        -[\pi_{11} W]\,(F^{11})-6[\pi_{12} W]\,(F^{11},G).
$$
Only the **free-current representatives** of the cohomology
classes are evaluated at $G$. No operation replacing one
arbitrary cyclic Lie word by a gravitational tensor is needed.

Two conclusions follow.

* For both auxiliary equations use $dU_j=\pi_j W$ for
  $j=12,11$. First reduce $\pi_{12}\widetilde H+U_{12}$
  to its four-vector current representative. Pull it back to
  the bulk. Its $d_0$ is $-R_{12,5}$. Add it and recompute
  $\widetilde H$ with all twelve single gravitational replacements
  at six vectors. The pure insertion $W$ uses only lower
  determinant orders and stays fixed. Then the new
  $\pi_{11}\widetilde H-L+U_{11}$ gives a six-vector primitive
  of $-R_{12,7}$. Each change at determinant twelve acts
  there only by $d_0$.
* For the **physical** eleven-form equation it suffices that
  $[\pi_{11} W]\,(F^{11})+6[\pi_{12} W]\,(F^{11},G)=0$. Take a
  primitive of $-R_{12,7}$ directly. A test of $\pi_{11}W$
  alone would still require the vanishing of the second term.
  This route does not assert exactness of $R_{12,5}$.

For the two corrections the powers $m$ of $t$, the input counts
$(h,w)$ and the holomorphic derivative counts $5\cdot12+h-w$
including extraction from the potentials are
$$
\begin{array}{c|cc|cc}
 m&h&w&\text{input derivatives}&\text{defect derivatives}\\\hline
 13&4&12&52&53\\
 14&6&11&55&56 .
\end{array}
$$

## Preserving the physical choices

Use the same [bulk flows](../wall/branch.md#changing-the-representative)
on the region
$$
       \{n\le12,\ m\le14\}\ \cup\ \{n\le10,\ m\le16\}
$$
where $n$ is determinant order. If the $m=13$ correction
at $n=12$ has been omitted, its outstanding defect cannot
feed any other retained position. Indeed an operation taking
it to $(n,m)=(12,14)$ could only be a tree with added
bidegree $(0,1)$. Every interaction or generator at $n=0$
has $m=0$ by $2n=m+w-1$ and nonnegative $w$ for integral
bulk degree, except a putative $(m,w)=(1,0)$. That pair is
absent by [initialization](../wall/initial.md) and none of the
chosen generators has power one. Higher-loop insertions
increase $n$. This also applies to the flow of the defect,
which is linear in the current defect. Thus no missing
odd equation enters the retained even equation.

The [matched power-twelve tail](retained.md#retaining-the-fourteenth-power)
now overlaps the added $n=12$ position at $w=13$. After
the lower matching, its difference at this count is
$d_0$-closed since the choices agree through $w=11$.
Its input has two positive vectors, ordinary vector degree
seven and principal weight $45$. The [fixed-count vanishing](../wall/extension.md)
and [translation comparison](../wall/branch.md#translation-comparison-at-fixed-count)
give a $d_0$-primitive. Its $d_2$ image has $n=13$.
Use the entire earlier power-twelve flow, including its tree
with the curvature interaction at fourteen. The new
thirteen-form adjustment itself cannot enter that tree at
$n=12$ since the curvature interaction has positive determinant
order. This retains the same first six physical coefficients.

## The odd interaction at power fourteen

At unit cubic coupling put $u=\hbar^2$ and use
$\lambda u^2=-2^{32}\pi^{20}t^{14}/6$. Let $A$ be the
closed coefficient at power seven and $Y$ the normalized
coefficient at fourteen before the three power-seven changes.
Subscripts give field-strength counts. Write $R_7$ for the
[physical residual](../filtered.md#the-seventh-order-class)
with its factor $\lambda u^2$ removed. A bulk tree removes
one form and one vector. Only the two power-seven terms
can contribute an odd pair, giving
$$
\begin{aligned}
 d_0Y_{11}+d_2Y_9+(R_7)_{11}
  =\frac{3}{2^{32}\pi^{20}}\big(
        2\{A_2,A_{10}\}+2\{A_4,A_8\}+\{A_6,A_6\}\big).
\end{aligned}
$$
Use the [three generators](sextic/#the-physical-interaction)
$Z_0+Z_2$, $Z_4$, $Z_6+Z_8$ in that order. After the first
two changes $A''$ starts at $A''_6=A_6-d_2 Z_4=d_0 Z_6$.
For the total changes of the normalized coefficient one gets
$$
\begin{aligned}
 \frac{2^{32}\pi^{20}}6\Delta Y_9
   &=\{A_8,Z_2\}+\{A_{10},Z_0\}+
                    \{A_6-\tfrac12 d_2Z_4,Z_4\},\\
 \frac{2^{32}\pi^{20}}6\Delta Y_{11}
   &=\{A_{10},Z_2\}+\{A_8,Z_4\}+\tfrac12\{A''_6,Z_6\}.
\end{aligned}
$$
Indeed for the current interaction and generator the change
in these units is $\{A-\tfrac12(d_0+d_2)Z,Z\}$, integrating
the velocity over the unit interval. After the first two
flows the source at eleven is $3\{A''_6,A''_6\}/(2^{32}\pi^{20})$.
The last change starts precisely at eleven and has
$d_0\{A''_6,Z_6\}=-\{A''_6,A''_6\}$. It follows if the joint contact class above vanishes that
$$
             d_0(Y+\Delta Y)_{11}
              +d_2(Y+\Delta Y)_9+(R_7)_{11}=0
$$
with the five preceding equations unchanged.

The [coefficient check](through-eleven.py) verifies the
two projections, determinant counts, and the signed flows.
It assumes no values for the wall insertion.

~~~sh
python3 -IB through-eleven.py | cmp - through-eleven.log
~~~
