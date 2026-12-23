# Computing polarized cubic Jacobian coefficients

These are the formulas used for the [two- and three-slot equations](mixed-symbol.md). Put $a=1$ and $\beta=-24/5$. A slot is an index $(j,k)$ of a positive-weight jet $u_{j,k}$ in the [total derivative coordinates](mixed-trace.md). The slots are labelled even when some indices agree. A subscript $E$ denotes the mixed derivative in the indicated subset of slots at the pure cubic $P=y^3$. Thus the product rule sums over ordered disjoint decompositions of $E$. Equivalently, assign independent parameters with square zero to the slots and take the coefficient of their product. Let $w_E$ be the sum of their weights $3j+k-1$.

## Inverting the total derivative

Write $M_{j,r}^\ast=M_{r,j+r}$ using the [Laurent moments](mixed-regular.md#the-finite-differential), including the dependent entries at $j<0$. For $r\ge2$ the coefficient of $x=c_{2,0}$ in the differential gives
$$
 X M_{j,r}^\ast
  =(2j+2r+3) M_{j,r+1}^\ast
      -r\sum_{\substack{n\ge0\\\text{radial powers}}}(2n+5)b_{n,2} M_{j+1-n,r-1}^\ast .
$$
Indeed the bare Hamiltonian $z^2$ has the sole compensator derivative $H_0'(R)=-\sum_{\substack{n\ge0\\\text{radial powers}}}(2n+5)b_{n,2}R^n$. The moments with $r=1$ are zero.

Use the flow variable $t$ with $X=d/dt$. The $r=2$ initial series are $\sum_{\substack{k\ge0\\\text{Taylor orders}}} u_{j,k}t^k/k!$. At the pure cubic only $b_{0,2}(t)=\beta t$ is nonzero among them. A slot $(n,l)$ contributes $t^l/l!$ to $b_{n,2}(t)$. Cubic homogeneity forces the $E$ coefficient of the shifted moment along this flow to be
$$
            t^{w_E-m} A_{j,r}(E),\qquad m=3j+r-3 ,
$$
with zero coefficient if $w_E<m$. Here $A_{j,r}(E)$ is a numerical coefficient. The desired jet at $t=0$ uses only $m=w_E$. For $r>2$ the preceding differential gives
$$
\begin{aligned}
 (2j+2r+1)A_{j,r}(E)
 ={}&(w_E-m+1) A_{j,r-1}(E)-24(r-1) A_{j+1,r-2}(E)\\
 &+(r-1)\sum_{\nu=(n,l)\in E}
         \frac{2n+5}{l!} A_{j+1-n,r-2}(E\setminus\{\nu\}).
\end{aligned}
$$
The boundary values at $r=2$ are just the coefficients of the initial series. Terms with $r<2$ or $2j+r<2$ in this recursion are zero. This gives the inverse jets in increasing $r$, without solving for the potential.

## The radial volume

Write $s=R-zy$. By the [radial inversion formula](mixed-closed.md#inverting-the-radial-potential), the series $\Psi=(2/3)\partial_R Q^{3/2}$ has constant-in-$y$ term $s^{1/2}$ in the independent variables $s,y$. At $r\ge2$ its coefficient of $s^{j-1/2}y^r$ in the $E$ derivative is
$$
           \frac{2j+1}{3}\frac{(3/2+j)_r}{r!} A_{j,r}(E),
            \qquad r=w_E+3-3j .
$$
All other powers of $y$ at this shift vanish. The square $\Psi^2=Q Q_R^2$ is regular in $s,y$. For its $s^n$ coefficient, $n\ge0$, sum over the two shifts adding to $n+1$ and over all ordered decompositions of $E$ into two subsets. Both shifts are bounded above by the larger of $1$ and $\lfloor(w_E+1)/3\rfloor$, so the lower bound follows too. Finally substitute $s=R-zy$.

To obtain the planar coordinate variations in the [cubic normal form](mixed-jacobian.md), use the two factors $V-UY-Y^3$ and $Y_y^2$. At each nonempty $E$ subtract all known products using only proper subsets from the coefficient of $\Psi^2$. The remaining term is
$$
       V_E-yU_E+2Q_0\partial_y Y_E+(Q_0)_yY_E,\qquad Q_0=R-zy-y^3.
$$
Divide in descending $y$ powers as in the normal form. The polynomial implementation records $z^iR^ky^l$ by the integer $256^2 i+256 k+l$. Each exponent in the computations through weight 60 is less than $256$ since the largest spatial weight before differentiation is at most $60+9$.

## The inverse Jacobian

At fixed formal parameters put $u=U-z$, $v=V-R$. The density of planar area in the new coordinates is
$$
      J(z,R)=\sum_{\substack{i,k\ge0\\\text{Taylor orders}}}\frac{(-1)^{i+k}}{i!\,k!}
                       \partial_z^i\partial_R^k\big(u^i v^k\big).
$$
Here the arguments on the left are dummy variables for the new coordinates. To prove the identity, pair with any Laurent monomial by taking the coefficient of $z^{-1}R^{-1}$. The formal coordinate change preserves the residue of a top form by deformation from the identity, since the infinitesimal change is an exact form. Taylor expansion of the test monomial at $(z+u,R+v)$ and integration by parts give the displayed sum. All expansions are finite in the square-zero parameters. For up to three derivatives only $i+k\le3$ is needed. The code uses this sum with the labelled product rule.

All ranks use the same prime $1009$. Numerical divisions in the recursions and row reduction use modular inversion with a required unit. In the [rank output](mixed-symbol.log) the pair and full lines give weight, divisor parameter $D$, linear and quadratic column counts, rank and remaining upper bound. The triple lines give weight, the two variable first indices, the pole $p$, cumulative rank and remaining upper bound.
