# The last positive-degree vector in the length test

Use [the pole filtration](mixed-length.md#the-two-leading-pole-maps) at exterior count three. Let $u$ denote the rotation pole and $h$ the summed vector degree in [equation (2)](mixed-length.md#a-second-grading-on-the-letters) there. We calculate the step $u+h=2$. At ordinary degree $D=T+12$ this is length zero. **That entire step vanishes.** Together with the higher-length calculation, the only possible first term of a count-three relative cohomology class at this degree now has length $-1$ and $u=1,h=0$.

Consequently the [scalar output](mixed-four.md) of two actual triples agreeing through length $-3$ has the same cohomology class on the mixed frame. In particular the test now needs only signed lengths
$$
                            -5,\ -4,\ -3
$$
of the three inputs. At $D=T+8$ the $u+h=2$ step admits the smaller test below.

## The two vector grades

Let $U=H_{0,1}$, $S=T_{0,1}$ and $T_{0,j}=y^j\partial_t$. These fields with $j\ge1$ generate the degree-zero fields left after the two translations. On the grade-one ideal use
$$
        V=V_1,\qquad C_j=H_{2-j,j}\quad(0\le j\le2),
          \qquad W_l=T_{1,l}\quad(l\ge0).
$$
Use the [Rees domain](mixed-length.md#the-two-leading-pole-maps) with the same higher potential coefficients. In this calculation write $F=D_f$, $A=D_\alpha$, $B=D_\beta$. The leading pole form satisfies
$$
           \ell(V)=F,\quad \ell(C_0)=-3B,\quad
           \ell(W_0)=-A/2,\quad \ell(W_l)=0\quad(l>0).
$$
For the second identity the $y,t$ components of $H_{2,0}$ are $-3zy,3zt$. The derivative of $dy\wedge dt$ is $-3dz\wedge d(yt)$. Also $\ell(C_1)=\ell(C_2)=0$ by weight.

We use the induced actions on **coefficients**, given by the negative infinitesimal action on potential tests. Keep pole order $P$ fixed. On $F,A,B$ one has
$$
 \begin{array}{c|rrr}
      &F&A&B\\ \hline
 S&0&0&A\\
 U&3B&0&0\\
 T_{0,2}&A&0&0
 \end{array} .
$$
For example the variations by $U$ and $T_{0,2}$ send $ft$ to $3fyt$ and $fy^2$ respectively. Passing to derivative coordinates gives the first column. All three actions preserve the ring independent of $F$. On the positive coefficients they are the [induced linear actions](../../curvature-coupling/fourth-order/pencils/BRACKETS.md#bracket-computation), omitting terms replaced by a supported factor since those lower $P$. The cubic coefficients are fixed by $U,T_{0,2}$. These actions preserve the two translation relations. The two translation duals and the common simple-pole factors give no additional trace term: the linear actions on each of the relevant blocks have zero trace.

Normalize a top-pole cocycle to [the single rotation pole](mixed-length.md#the-next-pole-equation), now with $h=1$. Its coefficient $x$ is a linear form on the grade-one ideal, defined modulo multiples of $\ell$ by the double-pole boundary. In the next equation read the two translation duals, one degree-zero field $X=U$ or $T_{0,j}$ with $j\ge1$, and one grade-one field $C$. The result modulo the two translation multipliers is
$$
             X x(C)-x([X,C])=\ell(C)\,y(X),                    \tag{1}
$$
where $y$ comes from $P-1$ at rotation pole two, with the sign absorbed in $y$. Indeed the action of $C$ on commuting letters requires $\gamma$ and so kills the top simple pole. Brackets with translations cannot contribute except through the trace just considered. The part increasing $P$ contributes only the last term in the pole form. No closure of $y$ is required for (1).

## The only possible coordinate

Normalize $w=x(V)$ to be independent of $F$ by subtracting a multiple of $\ell$. This is allowed on the cochain by (3) of the [length calculation](mixed-length.md#the-two-leading-pole-maps). In particular $V$ pairs with $D_f$ with coefficient one there. Since $[S,V]=0$, (1) gives $Sw=F y(S)$, hence
$$
                          Sw=0,\qquad y(S)=0.                    \tag{2}
$$
We claim $w$ determines $x$ modulo the stated boundaries.

Here is a proof that keeps the correction $y$. Use $t=y(U)$ and the [vector brackets](../../curvature-coupling/fourth-order/pencils/BRACKETS.md#bracket-computation). In detail,
$$
 \begin{aligned}
 [U,V]&=-C_0,& [U,C_0]&=4C_1,& [U,C_1]&=3C_2/2,\\
 [S,C_0]&=6W_0,& [S,C_1]&=9W_1,& [S,W_l]&=0,\\
 [U,W_l]&=-(l+3)W_{l+1},& [S,U]&=3T_{0,2}.
 \end{aligned}
$$
Thus (1) gives
$$
 \begin{aligned}
  x(C_0)&=Ft-Uw,& x(W_0)&=Sx(C_0)/6,\\
  x(C_1)&=(Ux(C_0)+3Bt)/4,&
  x(W_1)&=(-At/2-Ux(W_0))/3.                                  \tag{3}
 \end{aligned}
$$
It suffices to prove $x=0$ at $w=0$. Then $x(W_0)=FSt/6$, so $Sx(W_0)=0$ gives $S^2t=0$. Next
$$
      x(W_1)=-At/6-BSt/6-FUSt/18 .
$$
Using $Sx(W_1)=0$ gives
$$
                      (2A+F T_{0,2})St=0 .
$$
This operator is injective. On the lowest power $F^i$ of a nonzero polynomial its coefficient is multiplied by $(2+i)A$, since $T_{0,2} F=A$. The domain has characteristic zero and $A\ne0$. Hence $St=0$. Finally $Sx(C_1)=9x(W_1)$ gives
$$
                      (4A+F T_{0,2})t=0
$$
and the same argument gives $t=0$. Now (3), followed by the brackets with $U$, gives $x=0$ on the whole grade-one ideal. This proves the claim.

## The shear character

For the weights in [the mixed table](mixed-four.md#the-letters-before-fixing-a-cubic) use
$$
                      \omega=(2m+e-E-2k)/4 .
$$
The coefficient of $y^i t^{n-i}$ has $\omega=2i-n$. The quadratic duals have the dual weights. They and the homogeneous binary coefficient spaces are ordinary finite-dimensional $\mathfrak{sl}_2$ strings, with $S$ lowering $\omega$ by two. The two translation relations form a doublet, so the quotient also decomposes into such strings. Equivalently the Rees generators are the three signed minors, a binary quadratic representation. This auxiliary action is used on the coefficient space only, at fixed Hessian derivative degree and other weights before torus projection. Each fixed block is finite.

On an invariant count-three input the total $\omega$ is $(D-T-14)/2$. In the normalized term $w$ the two translation duals sum to zero, the three simple quadratic poles sum to zero, the simple $f$ and $\gamma$ poles cancel, and $V$ contributes $-2$. Hence the coefficient space of $w$ has weight
$$
                        (D-T-10)/2 .
$$
At $D=T+12$ this is $+1$, on which the lowering map has zero kernel. Thus $w=0$ by (2). The top pole is removable by the preceding argument. Descend in $P$ to eliminate length zero for the length-preserving differential. Since all larger lengths were [already eliminated](mixed-length.md#the-next-pole-equation), the count-three cohomology of the subcomplex $L\ge0$ vanishes at $D=T+12$ for $\partial_0$. As in that calculation, propagate each length cutoff unchanged to the adjacent degrees.

At $D=T+8$ the weight is $-1$. Its kernel dimension is the multiplicity at $-1$ minus that at $-3$. The [replay](mixed-one.log) gives
$$
 \begin{array}{c|rrr}
  T&7&9&11\\ \hline
  \text{weight }-1&1541645&17941587&176644412\\
  \ker S&30932&286457&2329179 .
 \end{array}
$$
For these counts, remove the two translations, $V$ and the simple $f,\gamma$ poles. Their totals $(E,e,m)$ are $(-1,-3,0)$. Use the same [two forbidden products](mixed-four.md#two-translations-on-all-cubics) on the remaining Hessian and positive coefficients. Decreasing $\omega$ by two decreases $m$ by four. The reflection condition follows at the required weight from the count congruence. Only the auxiliary character uses the other weight. These are dimensions before imposing (3) and its remaining equations. Run `python3 -IB mixed-one.py | cmp - mixed-one.log`.

## The cutoff for the joint output

Repeat the [difference argument](mixed-length.md#consequence-for-the-three-inputs) on two triples agreeing through $L=-3$. Their first two differences start at $L\ge-2$, so subtraction of the two full truncated boundaries works by the earlier vanishing at $D=T+8$. The last difference $w'$ still starts at $L\ge-2$. Now $\gamma^2 w'$ starts at $L\ge0$ in degree $T+12$ and is closed. The proved vanishing makes it exact, so $w'$ can be changed by a boundary into the kernel of $\gamma^2$. This proves the determination of the output class through length $-3$, with the comparison already valid before restriction to noncubes.
