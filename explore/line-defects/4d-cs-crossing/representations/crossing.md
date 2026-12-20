# Scattering a defining probe through a general quantum line

Use the two [ordered solutions](README.md), with $U$ first and $V=\mathbb C^N$ second. Keep $E_1=\pm F/2$ on $U$ and **zero** first derivative on $V$. Here $T$ is the trace tensor with eigenvalues $x_i=\lambda_i+1-i-|\lambda|/N$ in the addable channels. Keep the same expression $x_i$ also for nonaddable rows when taking products over all rows.

For spectral difference $z$ and angle $0<\theta<\pi$ set
$$
 u=z-\frac{N\hbar}{2\pi}\theta,\qquad w=\frac{u}{\hbar}+\frac N4 .
$$
Let $A$ be the [defining scalar](../bending/README.md) as a function of the dimensional spectral difference. The sum of ordered diagrams is
$$
 \boxed{\begin{aligned}
 R_+(u)&=H(w)(I+T/w),\qquad R_-(u)=R_+(-u)^{-1},\\
 H(w)&=\frac{w}{w-|\lambda|/N}
 \prod_{\substack{(i,j)\in\lambda\\\text{boxes}}}
 A\big(\hbar(w-|\lambda|/N+j-i)\big).
 \end{aligned}}
$$
All arguments are expanded at large $u/\hbar$. The displayed shift of $N/4$ follows from differentiating the ordered one-exchange integral. A translation of the first line by $\ell\hbar$ adds $\ell\hbar$ to $u$.

## The tensor ratio

The [two orderings](../README.md#the-two-orderings) give $T^2/2$ at order $(\hbar/u)^2$ before the first derivative. Indeed the opposite order differs by $NT$ by the commutator, giving the angular shift already included in $u$. Their bulk competitors vanish by exterior degree. The extra single exchange has derivative $\partial_z(1/z)=-1/z^2$. It therefore contributes $\mp(T^2+NT/2)/2$ modulo the identity by the trace-tensor calculation. In particular
$$
 R_+(u)=I+\frac{\hbar}{u}T
   +\frac{\hbar^2}{u^2}\left(-\frac N4T+\text{scalar}\right)
   +O((\hbar/u)^3).
$$

Use the [three translated straight lines](../bending/README.md#5-several-straight-lines-and-the-triple-crossing) with increasing slopes, carrying $U,V,V$. The proof uses only positive crossings, the vanishing two-input contacts, and separated spectral positions. Odd jet order changes neither its estimates nor its word signs. For the two shifted $U,V$ separations $u,v$, the defining pair has separation $v-u$. Its scalar cancels, giving
$$
 R_1(u)R_2(v)(I+\hbar P/(v-u))=
 (I+\hbar P/(v-u))R_2(v)R_1(u).
$$
Use the [two-row multiplicity space](README.md#necessity-from-two-added-boxes) for $x,y$. By equivariance the positive-branch matrix there is $R_i(u)=a(u)I+b(u)T_i$ with the same affine interpolation on either copy. Multiplication gives $[P,T_1]$ times
$$
 b(u)b(v)+\frac{\hbar}{v-u}\big(a(u)b(v)-a(v)b(u)\big)=0.
$$
The commutator is nonzero. Thus $a(u)/b(u)-u/\hbar$ is constant, and the two computed orders give $N/4$. This holds for every pair, so all eigenvalue ratios are $(w+x)/(w+y)$. The trivial line has $T=0$, $H=1$ directly.

## Returning in two orientations

Reflection in the first line changes a crossing with $e$ edges and $v$ bulk vertices by $(-1)^{e+v}$. If the total jet order is $j$, replacing the spectral difference by its negative gives $(-1)^{e-v+j}$. The additional factor $(-1)^j$ exchanges the two branch choices by uniqueness of the contact recursion. The defining coupling is even. Perform the tangent translations **after** this reflection, as in the [two bends](../bending/README.md#3-inversion-and-reversal-of-order). For the reversed second line write $(a\otimes b)\star(c\otimes d)=ac\otimes db$. The two limits give
$$
 R_-(-u)R_+(u)=I,\qquad
 R_+(u)\star R_-(-u-N\hbar)=I .
$$
In particular the second identity involves the inverse at $u+N\hbar$.

For invariant $M$ on $U\otimes V$ write $\operatorname{Tr}_V M$ for the scalar multiplying $I_U$ in its partial trace. Then
$$
 T\star M=MT+NM-(\operatorname{Tr}_V M)I .
$$
Indeed the $ir$ matrix entry on $V$ has terms $\rho(E_{rj})M^i{}_j$ contracted over $j$. Moving the generator to the right gives $MT$ and the commutator is $M^i{}_r-\delta^i{}_r M^j{}_j$ for **each fixed** $j$ in this component calculation. Summing the commutator gives the stated correction.

Put $M=(I+T/(w+N))^{-1}$. The second bend now reduces to
$$
 \frac{H(w+N)}{H(w)}
 =\frac{w+N-\operatorname{Tr}_V M}{w}
 =\frac{w+N}{w}
  \prod_{\substack{1\le i\le N\\\text{rows}}}
  \frac{w+N+x_i-1}{w+N+x_i}.
$$
To obtain the last equality, the normalized trace weight of the $i$th projector by the Weyl dimension formula is
$$
 \frac{\dim U_{\lambda+\Box_i}}{\dim U}
 =\prod_{\substack{j\ne i\\\text{rows}}}
      \frac{x_i-x_j+1}{x_i-x_j}.
$$
The product vanishes for a forbidden row. It is the negative residue at $y=-x_i$ of the product of $(y+x_j-1)/(y+x_j)$ over rows. Partial fractions at $y=w+N$ give the trace formula.

The constant term $H(\infty)=1$ fixes the solution uniquely. A first nonconstant term $c w^{-p}$ of a periodic quotient would contribute $-Npc w^{-p-1}$ to its forward difference. To verify the boxed answer put $y=w+N-|\lambda|/N$. The defining scalar ratio for a box $(i,j)$ is
$$
 \frac{(y+j-i)^2}{(y+j-i-1)(y+j-i+1)} .
$$
Along one row these multiply to $(y+1-i)(y+\lambda_i-i)/((y-i)(y+\lambda_i+1-i))$. The first ratio telescopes over rows to $y/(y-N)$ and the prefactor $w/(w-|\lambda|/N)$ supplies the rest. This derives the product without an assumption about coincident lines.

## Rationality and the adjoint probe

The full matrix is rational in $u/\hbar$ precisely when the $N$ integers
$$
 \lambda_i+1-i,\qquad 1\le i\le N,
$$
are pairwise distinct modulo $N$. Indeed for a rational solution of the step equation the total order of zeros minus poles in each orbit under $w\mapsto w+N$ must vanish on its right-hand side. The factor $(w+N)/w$ contributes zero in every orbit. For the remaining factors the condition is invariance of the residue multiplicities under the shift by one, so each residue occurs once. Conversely pair each zero and pole on the same orbit. Their ratio of linear factors is a finite telescoping quotient of translates, so there is a rational solution up to normalization. Its order at infinity is zero, since the right-hand side has vanishing $w^{-1}$ coefficient. Normalize the leading coefficient to one. Uniqueness completes the test. Rationality forces $N$ to divide $|\lambda|$ by summing residues, but at $N=3$ the center-neutral shape $(4,2,0)$ has residues $(1,1,1)$, so this charge test alone fails.

For $U$ adjoint, $\lambda=(2,1,\ldots,1,0)$ and the three channels at $N\ge3$ have $x=1,-1,-N$. The step ratio is $(1-w^{-2})/(1-(w+N)^{-2})$, hence
$$
 R_+(u)=\frac{w(wI+T)}{w^2-1},\qquad
 \left(\frac{w}{w-1},\ \frac{w}{w+1},\ \frac{w(w-N)}{w^2-1}\right)
$$
are the matrix and its eigenvalues in this order. For the negative branch take the reciprocal of each at $w\mapsto N/2-w$. The first channel has a pole at $w=1$, the second at $w=-1$, and the third at both poles. No translation can identify the two branches, since the ratio between any two channels would require a shift depending on their sum. At $N=2$ the middle channel is absent.

Run `python check.py | diff - check.log` in this directory with NumPy, SymPy and python-flint. The [replay](check.py) checks the six original words, cyclic equations, defining-probe equations and closed adjoint answer independently in finite representations.
