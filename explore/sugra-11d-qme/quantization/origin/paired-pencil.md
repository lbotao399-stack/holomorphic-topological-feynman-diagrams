# Two previous bulk choices do not change the pencil tests

On the [calibrated branch](../filtered.md) at unit cubic coupling compare any two strict lower solutions, with regular polynomial coefficients and the fixed first terms. The following restrictions of the difference of their next residual classes vanish on the **entire invertible three-space pencil stratum**.

| Residual | Coefficients required to agree through | Coefficients allowed to differ |
|---:|---:|---|
| 9 | 6 | 7, 8 |
| 10 | 7 | 8, 9 |

Thus the two tests at [order nine](nine-pencil.md) and all five tests at [order ten](ten-pencil.md) are insensitive to the two most recent choices. The statement is conditional on lower solutions. It makes no assertion that their common projections vanish.

## Projecting the two equations together

Write $W_j$ for the difference of order-$j$ coefficients and $D_k$ for the difference of residuals, stripping the prescribed powers of $\lambda,u$. Put $c=14\,155\,776\pi^{10}$, so $\lambda^3=u/c$. Use the [frame coefficient](../frame-insertion.md#projection-to-a-group-degree) $\Delta_f$ at degree $f=3$ for $k=9$ and $f=7$ for $k=10$. After projection use the following three terms.
$$
\begin{array}{c|ccc}
 k & A & B & L \\ \hline
 9  & \Delta_3 W_7 & \Delta_3 W_8 & c\Delta_3 D_9\\
 10 & c^{-1}\Delta_7 W_8 & \Delta_7 W_9 & \Delta_7 D_{10}
\end{array}
$$
Every positive-loop correction to a difference starts at least three orders later than that difference. Two changes first meet above $k$. Thus [the linear equations](../filtered.md#the-linear-equations) together with the relative insertion properties of $J,K$ give
$$
           QA=0,\qquad QB=-V_J A,\qquad [L]=[V_J B+V_K A].       \tag{1}
$$
Here $V_J,V_K$ denote the Hamiltonian derivations. The three terms have principal weight $5T$ and ordinary degree $d$ as follows.
$$
\begin{array}{c|ccc}
 k &(T,d)_A &(T,d)_B &(T,d)_L\\ \hline
 9 &(11,19)&(13,21)&(15,24)\\
 10&(13,17)&(15,19)&(17,22)
\end{array}
$$

Use the [simultaneous lift of the two equations](physical-pencil.md#transferring-the-previous-two-equations) to cochains supported at $f_{\rm const}=F(0)=0$. Here the integrated lengths $d-5$ are all at least twelve. For the support comparison check both adjacent [puncture degrees](frame.md), also at the degree of $V_J A$. At $T=11$ the puncture ends at fourteen and at $T=13$ it vanishes by the planar weight-twenty-six calculation. For $T>12$ it vanishes above eighteen. At $T=15$ the possible degree eighteen would require relative planar degree seventeen at weight thirty. The only such chain fills both translations and all cubics, quartics and quintics, attaining the minimum possible weight in length seventeen. It is invariant. Its boundary includes the bracket of $p^5,q^5$, giving $25p^4q^4$ with the other fifteen labels unchanged, up to orientation. No other pair gives that word. The nonzero invariant boundary remains nonzero in coinvariants by complete reducibility. Thus this last puncture degree vanishes as well. These checks give the required isomorphisms and (1) with a common lift.

## The fixed slices of the first term

Use the [fixed slice with three supports](physical-pencil.md#a-fixed-slice-with-only-three-supports) at $N=2,3$ for $k=9$ and $N=2,3,4$ for $k=10$. For $N=4$ take the ordered semisimple spectrum proportional to $(3,-4,1)$. The linear comparison is the distinct-root one with the [cyclic modes](resonances.md#a-normal-lie-algebra-on-a-spectral-chart) for this $N$. The surviving normal linear algebra is again the line of $\operatorname{diag}(1,0,-1)$. At $N=2$ use the full traceless block completed at zero. Keep all spectral variables throughout.

After the three shift residues let $a$ denote scalar degree in the remaining normal linear ghost $z$. It is $0,3$ at $N=2$ and $0,1$ otherwise. Let $h$ count nonlinear exterior normal letters. For each of $A,B$ the original degree is $T+11-f$, so the same block and excess counts give
$$
                   w_{\rm plane}=2(T-R),\qquad
                   n=5-f+2R-a-h .                               \tag{2}
$$
Use the planar degrees at weights $-2,0,8,14,22,28$, allowing also the absolute partners three degrees higher, and zero in the other needed weights by [the low planar ranks](toric.log), [weight twenty-two](../../further-twist/coherence/translations/area.md) and [the higher ranks](../planar-chains.md). The two translations give $R\le T+1$, and $h$ distinct lifted labels must have total cost at most $2R$. The [enumeration](paired-pencil.log) for $A$ gives only
$$
\begin{array}{c|c|c}
 R & n & h+a\\ \hline
 T-7 &9&1\\
 T-4 &7&9\\
 T-4 &10&6
\end{array}
$$

Since $A$ is globally closed, apply the [moving normal frame argument](physical-pencil.md#the-first-term-is-locally-exact) before fixing the slice. It removes the degree-one component by $H^1_{\rm dR}(SL_3)=0$. In every positive index it gives $\delta[P]=0$ for the ordinary restriction $P$ at $b=0$, so $HP$ detects $P$. For the degree-three component at the double root one may first take the ambient normal frame coefficient, since the $SL_3$ action is the corresponding block of the ambient frame action. Thus the [normal projection](eight-pencil.md#the-normal-projection-at-arbitrary-weight) after $H$ applies at Taylor weight $3R$ and signed form count $T-2R-1$. At $R=T-4$ the latter is negative and the sum of Taylor weight plus three times this count is nine. The [normal puncture bound](scalar-normal.md#the-puncture) makes the group ordinary, where the negative count is impossible.

At $T=13,R=6$ only $h=1,a=0$ remains. Here the count after $H$ is zero and the ordinary degree is $17-9=8$. Thus [the weight-eighteen scalar vanishing](eight-pencil.md#scalar-normal-cohomology-at-weight-eighteen) applies.

At $T=11,R=4$ also take $h=1,a=0$. The [two rank-two limits](vertical.md) apply to the uncontracted leading term. Indeed at $R<4$ (2) has no planar group for this term, by the same ranks, and the moving normal frame suffices for both radial identities. Now $r=T-2R=3$ and the length $m$ can only be two or three. The extra-letter argument applies since $r+R=7$ and $1-R<0$. In the first algebra of that calculation at exterior degree three the ordinary rank sums at signed counts zero and one are
$$
                     84=16+68,\qquad 852=230+622.
$$
Thus the pole bound is $q_* = m-3$ and the cleared degree of the leading scalar is
$$
                     3+1-2m+3(m-3)=m-5<0 .
$$
This excludes the generic restriction. The outgoing ranks on $\ker H$ from degree one at $N=2,3$ are respectively $26,36$, equal to the generic ranks. The first is the [nonzero nilpotent rank](doubles.md#equivariant-coefficients-at-the-collision), including the linear term. Consequently there is no torsion in the detecting group and the component vanishes on both formal charts. This proves $A=Qe$ in each required completed supported complex.

## The second term and the residual

Use the Hamiltonian identities $[Q,V_J]=0$ and $[Q,V_K]=-V_J^2$, with graded commutators. In (1) put $B'=B-V_Je$. Then
$$
                 QB'=0,\qquad V_J B+V_K A=V_J B'-Q V_K e .
$$
The [degree enumeration](paired-pencil.log) for $B'$ from (2), with the same two gradings as $B$, gives only
$$
                     n>9\qquad\text{or}\qquad n=9,\ h+a=5 .
$$
By the [derivation comparison](physical-pencil.md#the-hamiltonian-derivation-on-the-second-term) $V_J$ induces a regular derivation on the fixed slice and may be chosen equivariant under the physical planar $SL_2$. Its action cannot lower planar degree and removes at most one exterior letter from the combined $U,z$ factors. To detect the specified frame projection one needs $n=9$, no $z$, and exactly two exterior $U$ letters before $H$. The first set of rows has excessive planar degree. In the second, every term surviving at $z=0$ has at least four $U$ letters. Neither contributes.

The argument uses no restriction on the number of even nonlinear letters. It works over the full formal parameter ring. In particular reducing the comparison at the double root to its invariant complex retains the entire power series in $\operatorname{tr}(Z^2)/2$, by the free equivariant description of the block. At a distinct resonance the complete local ring retains every quotient by a power of the spectral parameter. Completion thus detects the torsion modules in [the order-ten test](ten-pencil.md#the-torsion-calculation), including the summand of length two. The fixed-slice comparison at $z=0$ is exactly the ordinary coefficient after taking the indicated ambient primitive, integrating the three shifts and setting $b=0$. Hence all the required scalar tests of the difference vanish. The global-image bounds at the two orders now prove the stated restriction result.

Run `python3 -IB paired-pencil.py | cmp - paired-pencil.log` for the ordinary and spectral ranks and the full degree lists.
