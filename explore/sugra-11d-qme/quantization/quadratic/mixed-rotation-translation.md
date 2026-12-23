# A translation test for globally represented inputs

Take the [ordinary scalar differential](mixed-four.md) $\partial_0$ on the noncubes. Keep exactly three higher factors, weight $55$ and the source of the rotation map to ordinary degree twenty. Work modulo the two output poles of $\gamma$. Consider the source allowing
$$
 \begin{array}{c|l}
 u& (r,s)\text{ in } f^{-r}h^{-s}\gamma^{-u}\\ \hline
 3&(1,1),(2,1),(1,2)\\
 u\ge4&(1,1).
 \end{array}
$$
On this graded piece the indicated poles form a subcomplex in transverse coordinates by the [passive transformation](mixed-trace-pair.md#the-whole-passive-transformation).

There is an additional necessary test when a count-three class comes from a **single global cochain before cubic localization**. Suppose its noncube scalar representative starts at three higher factors and this leading class comes from the displayed source. The joint support and translation tests leave **at most one dimension** there. It is detected by the coefficient of $I^{-1}J^{-1}$ at $(r,s,u)=(1,2,3)$ on the kernel word $(0,1,4)$ for the jet degrees $(4,4,19)$. Word indices start at zero in the [normalized basis](singular-transition.md#transition-matrices-over-the-punctured-plane). In particular the source without $(1,2,3)$ has zero image under these hypotheses.

This concerns the ordinary, globally represented input. For example multiplication by $\gamma^2$ identifies the input modulo the two output poles with the corresponding full row in degree $23$. One must still include the inhomogeneous equations when the two lower inputs are present. Classes coming from other passive poles or from lower higher-factor count are separate tests.

## Restriction to two translations

Invert $d$ in the cubic $ay^3+by^2t+cyt^2+dt^3$. Use the shear to set $c=0$, and take the [potential](mixed-anchor.md) with linear term $ft$ and quadratic part $\alpha y^2+\beta yt+\rho t^2$. On this slice $I=-3bd$, $J=27ad^2$. The noncube part is $D(I)\cup D(J)$.

Restrict to the two translations compensated to preserve $c=0$. In the potential-variation convention they are
$$
 X_y=\partial_y-\frac{2Y_{4,2}}{3d}\,y\partial_t,\qquad
 X_t=\partial_t-\frac{Y_{4,1}}{d}\,y\partial_t .
$$
Here $Y_{n,i}$ is the coefficient of $y^i t^{n-i}$ and the constant and $y$ outputs are discarded. Indeed $y\partial_t$ changes $c$ by $3d$ and the two translations change it by $2Y_{4,2}$ and $3Y_{4,1}$. The translations and shear close under brackets by their action on the potential modulo these two discarded terms. The sheared slice inherits a closed rank-two distribution. More explicitly $X_y\rho=0$, $X_t\rho=3d$. The bracket of $X_y$ with $(3d)^{-1}X_t$ is tangent to the slice, has no $\partial_y$ component and kills $\rho$, so it is zero. The opposite sign for both coefficient actions gives the same image calculation.

A global three-cochain restricts to zero on these two arguments. This is a cochain restriction since the brackets close. Contract the $X_t$ pair by the supported residue in $\rho$, using $(3d)^{-1}X_t$ as above. The flow to $\rho=0$ is formal in $\rho$, with only finitely many terms on each supported row. Commutation leaves the action of $X_y$ there. With one remaining vector, the top Čech coefficient is therefore zero modulo the action of $X_y$ and the two affine restrictions.

Project to the coefficient of $f^{-1}\alpha^{-1}\beta^{-1}$. The variations of these three arguments in order are
$$
              \beta,\qquad 3a-\frac{2Y_{4,2}}{3d}\beta,\qquad 2b .
$$
None contains the argument being differentiated, so a pole derivative contributes nothing to this projection. On the remaining regular jet coefficients the action splits into
$$
 D_0 Y_{n,i}=(i+1)Y_{n+1,i+1}\quad(n\ge4),\qquad D_0 a=D_0 b=D_0 d=0,
 \qquad D_1=X_y-D_0 .
$$
Here $D_1$ adds one higher factor. On a coefficient independent of higher factors it introduces only quartics.

Work modulo both affine restrictions by keeping only terms with both $I,J$ powers negative. For a polynomial of positive higher-factor count, $D_0$ is injective. Indeed at its largest jet degree $n$ the coefficients of $Y_{n+1,i+1}$ recover the separate derivatives with respect to $Y_{n,i}$. This holds over the Laurent coefficient space since $D_0$ leaves it unchanged. It also shows that no such image can consist solely of quartics. Thus if an image of $D_0+D_1$ starts at count three, its count-one equation forces the count-one primitive to vanish and the count-zero primitive to have zero $D_1$. The count-two equation then kills the count-two primitive. At count three the projected coefficient must be a $D_0$ image.

To apply this to the scalar representative, restrict the overlap before discarding the positive gauge pairs. In the [higher ideal](mixed-trace-pair.md#filtration-on-the-overlap-and-support), the positive gauge parameters start with one higher factor. The leading scalar functions pull back by their linear transverse rows on **all** original jets. Every change of a base coordinate due to these parameters would add a higher factor. On the overlap $I\ne0$ choose $\beta=0$ for the remaining translation, since $X_y\beta=2b$. The translation residue is common to the two descriptions. Indeed $h=6bd\alpha-9ad\beta$ on this slice. The Jacobian from $\alpha,\beta$ to $\beta/(2b),h$ is $-3d$. The leading coefficient on the simple poles thus has one common nonzero factor depending on $d$, which we omit. At $\beta=0$ the additional Hessian pole contributes the factor $(6bd)^{-1}$ on extracting one $\alpha$ term. We set $d=1$ in the test after this projection.

## One Laurent coefficient modulo the derivative

Retain $u=3$ and $I^{-1}J^{-1}$. The normalized cubic on this slice is $Jy^3/27-Iy^2t/3+t^3$. Use the [overlap numerators](mixed-trace.md#rows-from-the-overlap) $d^p\Delta^q$ times products of three kernel rows. The choices, in order of the shift $e$ of the varied jet, are
$$
 \begin{array}{c|ccc|cc|c}
 e&r&s&u&p&q&n_1+n_2+n_3\\\hline
 0&1&1&3&0&7&28\\
 1&1&2&3&1&8&27\\
 2&2&1&3&1&7&26\\
 3&1&1&4&0&7&25 .
 \end{array}
$$
For $e=0$ use the original rows. For positive $e$ vary one of the three factors, summing all choices. The changes use the coefficients of $\bar h,\bar f,\gamma$ respectively in the normalized kernel lift, with $\bar h$ the coefficient of $y^2$. On the present slice $\bar f=f$, $\bar h=\alpha=-h/(2I)$. Thus on a Hessian change multiply its row by $-1/(2I)$. There is no displacement of the jet here. For the separate **support** trace at $a=0,b=1$ the displacement is required. By the [Hessian formula](mixed-trace-next.md#moving-the-hessian) the original arguments there shift by $ch/(2I),-h/(2I)$. At $I=1$ this gives the two terms $cj/2$ and $-(n+1-j)/2$ on the previous row at indices $j-1,j$, in addition to $-d/2$ on the varied row at index $j$.

Let $v$ be the sum of normalized kernel weights before variation. The denominator $I^xJ^y$ satisfies $2x+3y=v+27$ for $e=0,2$, $v+29$ for $e=1$ and $v+25$ for $e=3$. At $d=1$ multiply by $(J^2-4I^3)^q/27^q$. The coefficient weight of the product on jet indices $i_1,i_2,i_3$ is $v-\sum i_j$, with an additional loss of four in the Hessian term and two in the rotation term. These losses include the displayed $-1/(2I)$. Consequently the $I^{-1}J^{-1}$ projection requires
$$
      i_1+i_2+i_3=20,\qquad
      (n'_1-i_1)+(n'_2-i_2)+(n'_3-i_3)=8 ,
$$
where $n'_j$ are the degrees after variation. As in the support trace, set $I=1$ and extract the $J^{y-1}$ coefficient of the numerator. This keeps the two tests on precisely the same overlap row.

For fixed $t$ power $l=n-i$ put $i_0=\max(0,4-l)$. In slot $j$ replace the letter $Y_{n,i}$ by
$$
                         \frac{q_j^{\,i-i_0}}{i!}.
$$
The $q_j$ here are three polynomial variables. Sort the $t$ powers and sum over permutations at equal powers. The action of $D_0$ becomes multiplication by $q_1+q_2+q_3$, so set $q_3=-q_1-q_2$. These $157$ coefficients must all vanish for a global restriction with the stated leading term.

## Joint ranks

As in the [source calculation](mixed-rotation-source.md), put $m=r+3s+2u-9$ and replace the exponent $14$ of the free denominator $d$ by $l=14+s-r$. The negative and regular words now have degree $m+l-v$. The Taylor order at retained indices $h_i$ is $\max(0,\lceil(l-\sum h_i)/2\rceil)$. The [calculation](mixed-rotation-translation.py) verifies full column rank on the regular words over the rationals. Sum the resulting overlap bounds in the order $0,3,2,1$. The [higher rotation quotient](mixed-rotation-source.md#the-simultaneous-rank) has zero count-three group, so the first two rotation levels suffice for the simple poles.

In each ordinary trace choose independent rows and pivot columns. Use the negative Laurent coefficients in the free kernel basis to select additional rows. Subtract the ordinary pivots and then the pivots of the reachable simple profiles, retaining their changes on all $157$ translation coefficients. The [replay](mixed-rotation-translation.log) uses $1000003$ for lower ranks. The final two columns below are cumulative lower ranks after including the diagonal pivots.
$$
 \begin{array}{c|r|r|r|r}
 \text{last shift added}&\text{overlap bound}&\text{diagonal}&
    \text{support}&\text{support and translation}\\\hline
 0&5559&5550&5550&5559\\
 3&7783&7769&7769&7783\\
 2&10780&10706&10741&10780\\
 1&14262&14172&14213&14261
 \end{array}
$$

At shift one on $(4,4,19)$ the word $(0,1,4)$ has total weight $24$. Its $I^{-1}J^{-1}$ coefficient in the free kernel basis is read from the binomial coefficients of $(J^2-4I^3)^8$, up to a common nonzero scalar. It is well defined on this highest Hessian pole by passage to the ordinary quotient. Appending this one column raises the certified rank to $14262$. Hence any remaining class is uniquely determined by this coordinate. Neither its occurrence in an actual input nor a nonzero physical obstruction is inferred from the lower ranks.

Run `python3 -IB mixed-rotation-translation.py | cmp - mixed-rotation-translation.log` with Python FLINT.
