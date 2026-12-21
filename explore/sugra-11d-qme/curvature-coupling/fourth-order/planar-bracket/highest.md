# Maximal symmetric length of the M2 commutator

Use the [Yangian parameters and modes](comparison.md). At $\sigma_3^{r-1}$ the greatest possible symmetric word length is $r$. To extract all those coefficients at once, replace $\sigma_3$ by $h\eta$ and the generators by $h\,t_{i,j}$, divide their commutator by $h$ and set $h=0$ in the rescaled basis. A term of length $l$ survives with power $h^{r-l}$. The [ordered recursion](comparison.md#exact-first-nonlinear-term) gives $r$ letters before symmetrization. Every commutation in changing basis increases the power of $h$ by at least one. The result is a Poisson bracket on the commutative polynomial algebra in the rescaled modes. Keep the names $t_{i,j}$ and $T(p)$ for their images.

For $z=[p,q]$ use the same $m(z)=2\sinh(\sqrt{\sigma_2}z/2)/\sqrt{\sigma_2}$. Divide the two incoming momenta over $r$ ordered probes by
$$
 x_i,y_i>0,\qquad
 \sum_{\substack{1\le i\le r\\\mathrm{probes}}}x_i
 =\sum_{\substack{1\le i\le r\\\mathrm{probes}}}y_i=1,\qquad
 \frac{y_1}{x_1}<\cdots<\frac{y_r}{x_r}.
$$
Write $k_i=x_i p+y_i q$, $I_0=p$, $I_i=I_{i-1}-k_i$, $I_r=-q$ and $A_i=[I_{i-1},k_i]$. Over this chamber,
$$
 \boxed{\displaystyle
 [\eta^{r-1}]\{T(p),T(q)\}
 =z^{r-1}\int \prod_{i=1}^{r}\big(m(A_i)T(k_i)\big)
                  \prod_{i=1}^{r-1}dx_i\,dy_i .}                 \tag{1}
$$
To recover the maximal-length part at $\sigma_3^{r-1}$, replace the product of $T$'s by its average over all orders. The same chamber and density follow from the [Wilson interval trees](path-heat.md).

At $r=1$ this gives $m(z)T(p+q)$. At $r=2$ take $u=1-x_1,v=1-y_1$ to recover the ordered triangle. At $r=3$ the [three-probe momenta](endpoint.md#the-tree) occur in path order one, three, two. In those variables
$$
 (x_1,y_1,x_2,y_2)=(1-u+au,av,cu,cv),\qquad c=1-a-b,
$$
with absolute Jacobian $cuv$ and areas $(av,cuv,bu)z$. Exchange of $p,q$ and reversal of all probes multiply (1) by $(-1)^{r-1}(-1)^r=-1$.

## Jacobi by angular transport

First take real momenta in an open angular sector narrower than $\pi$. Test the commutative symbols $T(k)$ on scalar functions of the momentum $k$. It suffices to work order by order on smooth tests of bounded support. For the auxiliary Moyal Lie algebra use plane waves $E_p$ with
$$
 [E_p,E_q]=m([p,q])E_{p+q},\qquad
 \langle E_p,E_q\rangle=\delta^{(2)}(p+q).
$$
The pairing is invariant by momentum conservation. For the unit direction $e_\theta=(\cos\theta,\sin\theta)$ transport from angle $s$ to $\theta$ by
$$
 U_{s,s}=1,\qquad
 \partial_\theta U_{s,\theta}=
 \eta\int_0^\infty \rho\,d\rho\,T(\rho e_\theta)
               \operatorname{ad}_{E_{-\rho e_\theta}}U_{s,\theta}.
$$
Transport preserves both bracket and pairing since its generator is inner. Denote the direction of $p$ by $\theta_p$, and let $A_p(\theta)=U_{\theta_p,\theta}E_p$. The kernel (1) summed over lengths is
$$
 \{T(p),T(q)\}=
 \frac{\operatorname{sgn}(\theta_q-\theta_p)}{\eta}
                  \langle A_p(\theta_q),E_q\rangle .             \tag{2}
$$
For $\theta_p<\theta_q$ the ordered expansion inserts $E_{-k_i}$. Each bracket contributes $m([I_{i-1},k_i])$. The delta function fixes $k_r=p+q-\sum_{\mathrm{probes}\ i<r}k_i$. Each remaining area element is $z\,dx_i\,dy_i$. The opposite order follows by invariance of the pairing. The term with no insertion vanishes in this sector.

For $\theta_k$ strictly between the angles of $p,q$, differentiation in the measure $d^2k$ gives
$$
 \frac{\delta\{T(p),T(q)\}}{\delta T(k)}
     =\langle E_{-k},[A_p(\theta_k),A_q(\theta_k)]\rangle .
$$
It vanishes outside the interval. Reversing the transport reverses the derivative's orientation and the prefactor in (2) together.

Take three distinct input angles in the order $p,q,r$, now using $r$ for the third momentum. Suppress the common transport angle. Put
$$
 W=\langle[A_p,A_q],A_r\rangle,\quad
 P_\theta E_x=\mathbf 1_{[e_\theta,x]>0} E_x,\qquad
 F_r(\theta)=\langle[A_p,A_q],P_\theta A_r\rangle,
$$
and cyclically. The scalar $W$ is constant. The projector commutes with the transport generator at $\theta$ since $x\mapsto x-\rho e_\theta$ preserves $[e_\theta,x]$. Only its moving boundary contributes to $F_r'$. The boundary measure on the negative ray is $+\rho\,d\rho$, on the positive ray $-\rho\,d\rho$. Away from $\theta_r$, the positive ray is absent from $A_r$. Indeed a transported momentum is $r-\sum_{\mathrm{insertions}\ j}k_j$, and all $[r,k_j]$ have the sign of $[r,e_\theta]$. Its determinant with $r$ therefore cannot equal $[r,\rho e_\theta]$ for $\rho>0$. Hence for $k=\rho e_\theta$
$$
 F_r'(\theta)=\int_0^\infty\rho\,d\rho\,
 \langle E_{-k},[A_p,A_q]\rangle\langle A_r,E_k\rangle .
$$
At $\theta_r$, $A_r=E_r$, so $F_r(\theta_r^-)=W$, $F_r(\theta_r^+)=0$. At $\theta_p$, $F_q(\theta_p)+F_r(\theta_p)=W$. In each summand the two partner momenta add to $-p$, so just one lies in the chosen half-plane. Collinear pairs give zero by the Moyal bracket. These relations hold cyclically.

In the next display the arguments of $F$ denote angles. Inserting (2) into the three nested brackets and splitting the last integral at $q$ gives
$$
\begin{aligned}
 \eta\sum_{\mathrm{cyclic}\ (p,q,r)}\{\{T(p),T(q)\},T(r)\}
 &=F_r(q)-F_r(p)-F_p(r)+F_p(q)\\
 &\quad+F_q(q^-)-F_q(p)-F_q(r)+F_q(q^+)\\
 &=W-W-W+W=0 .
\end{aligned}
$$
These pairing calculations use only finite ordered integrals at each power of $\eta$. In the nested brackets every terminal momentum lies in the sector, with their sum fixed to $p+q+r$. A linear functional positive on the closed input cone bounds all of them, so tests can agree with any polynomial on their support. This proves polynomial Jacobi by extension from the open sector.

In (1) the lowest determinant power is $2r-1$. Thus the degree at most two actions and the $t_{3,0}$ relation receive only the Moyal and ordered-triangle terms, exactly the [defining seed](comparison.md#which-algebra). Quadratic rotations give all brackets with cubic inputs. For $n\ge4$, $\{t_{3,0},t_{n-2,1}\}=3t_{n,0}$, since the second input has only one $y$. Jacobi and Leibniz then determine the higher brackets inductively. This proves (1) for the actual maximal symmetric words.

## Central coefficients and degenerations

Put $X_i=\sum_{\mathrm{probes}\ j\ge i}x_j$, $t_i=x_i/X_i$ and $u_i=X_i(y_i/x_i-y_{i-1}/x_{i-1})$, starting the previous slope at zero. Then $t_r=1$, $0<t_i<1$ for $i<r$ and the $u_i$ form an open unit simplex. Direct substitution gives
$$
\begin{aligned}
 x_i &= t_i\prod_{j<i}(1-t_j),&
 y_i &= t_i\sum_{\substack{1\le j\le i\\\mathrm{slope\ increments}}}
                u_j\prod_{j\le k<i}(1-t_k),\\
 A_i/z&=x_i\sum_{\substack{1\le j\le i\\\mathrm{slope\ increments}}}u_j,&
 \prod_{i<r}dx_i\,dy_i
     &=\prod_{i<r} t_i(1-t_i)^{r-1-i}\,dt_i\,du_i.
\end{aligned}
$$
The last equality uses the triangular Jacobians for $x(t)$ and $y(u)$ at fixed $t$. All moments reduce to beta integrals.

Evaluate at $t_{0,0}=c$ with every positive mode zero. Only pairs with equal odd degrees $d=2M-1$ contribute. For $1\le r\le M$, choose positive $m_i$ with sum $M$, so the $i$-th Moyal power is $2m_i-1$. Put $s_0=0$, $s_i=s_{i-1}+m_i$. The contribution to the coefficient of $\sigma_2^{M-r}\eta^{r-1} c^r$ in $\{t_{d,0},t_{0,d}\}$ is
$$
 \frac{(d!)^2}{4^{M-r}\prod_i(2m_i-1)!}
 \prod_{i<r}\frac{\mathrm B(2m_i+1,2(M-s_i))}{2s_i}
 =
 \frac{d!}{4^{M-r}2^{r-1}M}
 \frac{\prod_i m_i}{\prod_{i<r}s_i(M-s_i)} .
$$
Indeed successive integrations in $u_1+\cdots+u_i$ give $1/(2s_i)$ and the $t_i$ give the displayed beta functions.

For the discrete Dirichlet Laplacian on sites $1,\ldots,M-1$ the inverse has entries $G_{ij}=\min(i,j)(M-\max(i,j))/M$. Its minor on $s_1,\ldots,s_{r-1}$ equals $\prod_i m_i/M$. To see this, adjoin site $M$ in the matrix with entries $\min(i,j)$, subtract consecutive rows and columns to obtain diagonal gaps $m_i$, then take the Schur complement at $M$. Let $D$ be diagonal with entries $i(M-i)$. Summing the moments thus expands $\det(\sigma_2\,1+2\eta c\,GD^{-1})$. Its inverse factor $DG^{-1}$ acts on the basis $i(M-i)i^a$, $0\le a\le M-2$, by a triangular matrix with diagonal $(a+1)(a+2)$, by second differences. Consequently
$$
 \boxed{\displaystyle
 \left.\{t_{d,0},t_{0,d}\}\right|_c
  =\frac{d!c}{4^{M-1}}
    \prod_{j=1}^{M-1}\left(\sigma_2+\frac{2\eta c}{j(j+1)}\right) .}  \tag{3}
$$
At $\eta=0$ this is the Moyal value. At $\sigma_2=0$ it is $2^{-M}\binom{2M}{M}\eta^{M-1}c^M$. Equation (3) keeps only maximal lengths. The [finite quantum bracket](comparison.md#linear-coefficients) at $d=7$ has the additional term $7\sigma_3^2 t_{0,0}/2$.

Expansion of $[p,q]^d$ gives the antidiagonal entries
$$
 \left.\{t_{i,d-i},t_{d-i,i}\}\right|_c
 =\frac{(-1)^{d-i}}{\binom di}\left.\{t_{d,0},t_{0,d}\}\right|_c .
$$
Each nonzero block has rank $2M$. If $\eta\sigma_2\ne0$ and $c=-k(k+1)\sigma_2/(2\eta)$ for a positive integer $k$, precisely $M=1,\ldots,k$ survive, of total rank $k(k+1)$. At $c=0$ the rank is zero. For $c\ne0$ with both parameters zero it is two. All other ranks are infinite. The [classical M2 matrices](triangular.md) realize the finite-rank exceptional points.

Run `python3 -ISB highest.py | cmp - highest.log`. The [replay](highest.py) compares permutation-summed chamber moments with direct seed recursion through length eight, and central moments with (3) through degree fifteen.
