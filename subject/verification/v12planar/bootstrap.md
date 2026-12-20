# Row 22. Scope of the bootstrap

[Primary source](https://arxiv.org/pdf/2306.01039v2), pp. 15–19, 25–27 and 60–61. Equation (3.41) quantifies over the relative invariants (3.5), whereas the initial value $Q_1(b_1c_1)$ in (C.5) uses an open colour pair and the undifferentiated ghost. The following proof imposes (3.41) on the entire polynomial jet algebra, including those letters. It uses translation covariance, $SU(2)$ gauge and rotation covariance, (3.43–45), and the graded subset rule extending (C.2) to $n+1$ inputs. The result under these hypotheses does not prove uniqueness from tests on (3.5) alone.

## Existence

Use the [canon’s graph composition identity](../../foundations/text/sections/s09_quantization.tex), equation labelled bv-nilp, for $(H,T)=(2,0)$. The pure BF master equation at tree order is Jacobi. At one loop the symmetric cubic adjoint trace vanishes by transposing the three skew matrices. For $n>1$, an anomaly diagram requires $2n+1$ contractions but has only $n+2$ interaction vertices supplying one $b$ each. Thus the graph solution squares to zero. At the rooted insertion the [cubic fan rule](../../../sources/LLC_main.tex) at lines 2101–2147 selects $n+1$ letters and leaves two output letters. The one-loop triangle has nonzero coefficient by (C.3–4) and the simplex volume $1/2$.

Varying the formal loop variable scales the order-$n$ term by the $n$th power of the same constant. A second independent solution at first order is the operator $\partial^\alpha\tilde\xi_\alpha$ from (3.14). It annihilates each letter since $\partial^\alpha\partial_\alpha=0$, acts on pairs, and squares to zero since the odd $\tilde\xi_\alpha$ anticommute. It supercommutes with every graph term by the translation and cubic-vertex calculation in [row 29](README.md). It can therefore be added at first order with an arbitrary coefficient. On $b_Ac_B$ its value is $(\partial_\alpha c_A)(\partial^\alpha c_B)$. This supplies the diagonal colour channel missing on $b_1c_1$ in (C.4), independently of the transverse one. The argument uses the graph identity as an external input. It does not assume the printed higher-jet expressions (C.6–9).

## Highest differential order

Fix the lower loop orders. At order $n$, the difference of two solutions anticommutes with $Q_0$. For $n=1$ the same homogeneous equation applies directly. Its highest differential order is $n+1$. When $Q_0$ splits an input, keep the terms in which exactly one of the two new letters is used. Terms using both omit an original input and have lower differential order. The highest-order equation suffices for uniqueness.

Take $n$ even inputs $b$ and one odd input $c$, with adjoint indices left open. Generate jets by Taylor shifts at $0,w_1,\ldots,w_n$, with the last position for $c$. Translation fixes the first position. For two outgoing ghost waves with colour vectors $P,Q$ and momenta $p,q$, write $x_i=w_i^\alpha p_\alpha$, $y_i=w_i^\alpha q_\alpha$. Use $[p,q]=p_1q_2-p_2q_1$ for the two-dimensional determinant, and $[P,Q]$ for the adjoint bracket. The coefficient of the two ordered odd wave parameters has the form

$$
[p,q]^n T(P,Q;x,y),\qquad
T(Q,P;y,x)=(-1)^{n+1}T(P,Q;x,y).
$$

Here $T$ is an array in the $n+1$ input colour slots, bilinear in the wave colours. Rotation invariance pairs spinor slots by the antisymmetric tensor. A contraction between two shifts times a momentum determinant reduces to $x_i y_j-x_j y_i$. The excess of $2n$ momentum slots in (3.45) leaves exactly the displayed determinant power. This argument is coefficientwise in formal series.

For a third ghost wave of colour $R$ and momentum $r$, put $z_i=w_i^\alpha r_\alpha$. Denote by $\rho_R(z)$ the action of the adjoint matrix $[R,\cdot]$ on the anchored slot plus its action on each slot $i$ weighted by $e^{z_i}$. Using the metric of (3.20), $[R,\cdot]^A{}_D=f^A{}_{BD}R^B$. Replacing an output by $Q_0c$ produces $[P,Q]$ at $p+q$. Splitting an input produces the weighted adjoint action. The coefficient of three odd waves is therefore

$$
\sum_{\substack{(P,p,x),(Q,q,y),(R,r,z)\\\mathrm{three\ cyclic\ orders}}}
\left(
[p+q,r]^n T([P,Q],R;x+y,z)
-[q,r]^n\rho_P(x)T(Q,R;y,z)
\right)=0.
$$

The factor $1/2$ in $Q_0c$ cancels the two orderings. The minus sign moves the spectator ghost past the odd operation.

## One loop

For $n=1$, $x,y,z$ are scalars. In the orthonormal colour frame, the three invariant rank-four tensors give

$$
T_{AB}(P,Q;x,y)
=S(x,y)\delta_{AB}(P\cdot Q)
+U(x,y)P_A Q_B+U(y,x)Q_A P_B,\qquad S(x,y)=S(y,x),
$$

where $P\cdot Q$ uses the adjoint metric. With all three colours equal and $r=tq$, projection onto the two transverse slots gives

$$
(e^{ty}-1)S(x,y)=t(e^y-1)S(x,ty).
$$

The linear term in $t$ and symmetry give

$$
S(x,y)=S(0,0)\frac{e^x-1}{x}\frac{e^y-1}{y}.
$$

Subtract the corresponding multiple of the known triangle solution, leaving $S=0$. In the cyclic equation the coefficient of $[p,q]$ is

$$
D_R=T([R,P],Q;x+z,y)+T(P,[R,Q];x,y+z)-\rho_R(z)T(P,Q;x,y).
$$

The other two coefficients are its cyclic permutations. With the shift along the first axis, the second momentum components are arbitrary, so $D_R/z=D_P/x=D_Q/y$ as cross-multiplied identities. Take $P=R$ the first colour basis vector and $Q$ the second. In slots $(3,1)$,

$$
\frac{U(y+z,x)-U(y,x)}{z}
=\frac{U(y+x,z)-U(y,z)}{x}
=-\frac{U(z+y,x)-U(z,x)+U(x+y,z)-U(x,z)}{y}.
$$

At $x=y=z=t$ this implies $U(2t,t)=U(t,t)$. At $x=0$ it gives

$$
\partial_1 U(y,z)=\frac{U(y+z,0)-U(y,0)}{z}.
$$

Let $G$ be a formal primitive of $U(\,\cdot\,,0)$. Integrating from $y=t$ to $2t$ at $z=t$ gives $G(3t)-2G(2t)+G(t)=0$. For every degree $k\ge2$, $3^k-2\cdot2^k+1>0$, so $G$ is affine. Hence $U$ depends only on its second argument. In slots $(1,3)$ at equal arguments the same cyclic equation gives $U(0,2t)=e^t U(0,t)$. The series $e^{-t}U(0,t)$ is invariant under doubling, so

$$
U(x,y)=U(0,0)e^y.
$$

These two constants are exactly the two independent initial colour coefficients. In the executable check the triangle solution uses
$S(x,y)=2(e^x-1)(e^y-1)/(xy)$ and
$U(x,y)=-2\int_0^1 da\int_0^a db\,e^{ax+by}$.
The triangular region follows from the two endpoint weights $1-r_2,r_1$ on the simplex. The second solution has $S=0$, $U=e^y$.

## Orders two and three

Take $p,q$ independent and $r=tq$ in the cyclic equation. Cancelling $[p,q]^n$ and using exchange symmetry gives

$$
\begin{aligned}
&t^n T([P,Q],R;x+y,ty)
-(1+t)^n T(P,[Q,R];x,(1+t)y)
+T([R,P],Q;x+ty,y)\\
&\hspace{12pt}
=-t^n\rho_Q(y)T(P,R;x,ty)+\rho_R(ty)T(P,Q;x,y).
\end{aligned}
$$

For $n\ge2$ and $P=Q=R$ the coefficient of $t$ is

$$
\left(\sum_{\substack{1\le i\le n\\\mathrm{shifted\ slots}}}
 y_i\,\mathrm{ad}_P^{(i)}\right)T(P,P;x,y)=0.
$$

The superscript specifies the tensor slot acted on. For fixed generic $P$, diagonalize $\mathrm{ad}_P$ over $\mathbb C$. Since the $y_i$ are independent, a nonzero joint weight gives a nonzero linear form, which kills no nonzero formal series. Every shifted slot is therefore in $\ker\mathrm{ad}_P=\mathbb C P$. Constant gauge covariance gives the same conclusion for the anchored slot. Thus $T(P,P)$ lies in the line of $P^{\otimes(n+1)}$. Its entries are quadratic polynomials in $P$. For example, the entries with all slots $1$ and all slots $2$ satisfy

$$
P_2^{n+1} T_{1\cdots1}(P,P)=P_1^{n+1} T_{2\cdots2}(P,P).
$$

Coprimality and $n+1>2$ force both entries to vanish. Hence $T(P,P)=0$ and $T$ is skew in colours at fixed momenta.

Now set $Q=P$ with arbitrary $R$. The linear term in $t$ becomes

$$
\left(\sum_{\substack{1\le i\le n\\\mathrm{shifted\ slots}}}
 y_i(\partial_{x_i}-\partial_{y_i})-n\right)
T(P,[P,R];x,y)=0.
$$

In variables $x+y,y$ the eigenvalue in $y$-degree $k$ is $-k-n$. All coefficients vanish. The pairs $P,[P,R]$ span the exterior square of the adjoint, as seen by taking distinct basis vectors. Thus $T=0$.

## All-even inputs

After matching the $b^n c$ channel, let $[p,q]^n H(P,Q;x,y)$ be the remaining $b^{n+1}$ image on a bosonic wave $P$ and a ghost wave $Q$. In the highest-order equation take the outgoing bosonic momentum to be zero. The terms with a spectator ghost then vanish by the determinant factor. Splitting the bosonic output gives

$$
H([Q,P],R;y,z)-(-1)^n H([R,P],Q;z,y)=0.
$$

Taking $R=P$ shows $H(X,P)=0$ whenever $X$ is orthogonal to $P$. Bilinearity therefore forces $H(P,Q)$ to be $P\cdot Q$ times a colour array. Set all three colours equal again, with $r=p$ and $q$ independent of $p$. The only surviving term is $\rho_P(x)H(P,P;x,y)=0$. The same diagonalization works here since $1,e^{x_1},\ldots,e^{x_n}$ are linearly independent over constants. Each slot must lie along $P$. The array multiplying $P\cdot P$ is independent of $P$, hence zero. This proves uniqueness of this channel as well.

## Finite checks and limits

[bootstrap.py](bootstrap.py) builds the linear symbol equations without importing a kernel. The truncation through degree eight has 70 coefficients and rank 68. The equal-colour equation at degree nine only involves coefficients through degree eight because of the factor $e^z-1$. The order-two and order-three checks independently test the quadratic colour obstruction and the shifted Euler operator. [checks.log](checks.log) records their exact ranks.

The open-colour proof uses the master equation for that extension. It does not verify the printed coefficients in (C.6–9), settle uniqueness for an unspecified smaller test space, or establish scheme independence.

Signed by canon_review, AI reviewer.
