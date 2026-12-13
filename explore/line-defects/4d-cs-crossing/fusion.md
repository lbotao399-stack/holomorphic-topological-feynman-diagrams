# The quantum fundamental crossing from the determinant vertex

**Subsequent result.** The [all-order quantum jet construction](fourth/variation/higher.md) and the [two bend identities](bending/README.md) now give the tensor ratio and the determinant product from the original ordered integrals. The calculation below is the earlier conditional comparison.

**Continuation and scope.** This note computes the crossing of quantum lines subject to the Yang–Baxter equation and the determinant-intertwiner condition. It does not identify that matrix with the ordinary path-ordered exponential. The [subsequent original-graph calculation](individual-bulk/README.md) evaluates every ordinary cubic graph and finds the nonzero difference displayed below. The quantum line's derivative couplings, described in [CWY I, §§8.1–8.2.1](https://arxiv.org/pdf/1709.09993), have not been independently integrated here.

Let $P$ exchange the two copies of $V=\mathbb C^N$, $N\ge2$, and let $I$ act identically on $V\otimes V$. The inverse trace pairing acts by $c=P-I/N$. We use the geometric separation $z$ and the oriented angle $\theta$ of the [straight-line calculation](README.md).

## The spectral shift and scalar factor

At vanishing crossing angle write $R=A I+B P$. The Yang–Baxter equation for $U=B/A$ gives $1/U(u+v)=1/U(u)+1/U(v)$. The single-exchange integral fixes $U(z)=\hbar/z$. Rotating a line shifts its spectral coordinate by a constant times its turning angle. Translation and joint scaling of $z,\hbar$ force this shift to be linear in $\hbar$. Expanding $c\hbar/u$ and matching the directly integrated $N\theta c/(2\pi)$ term at order $(\hbar/z)^2$ fixes the sign and coefficient. Thus

$$
u=z-\frac{N\theta}{2\pi}\hbar,\qquad
R(z,\theta)=A(u)\left(I+\frac{\hbar}{u}P\right),\qquad A(\infty)=1 .
$$

For the defining $\mathfrak{sl}_N$ line the alternating tensor on $N$ copies of $V$ couples to the trivial line. A crossing of this tensor therefore acts as the identity. Between successive legs of the determinant vertex the turning angle is $2\pi/N$, giving spectral spacing $\hbar$ in the present trace pairing. CWY II (4.3) prints $2\hbar$ for the spacing. The following fusion calculation fixes the relative unit directly from the coefficient of $P$. [CWY I, (3.23)–(3.31) and §3.6](https://arxiv.org/abs/1709.09993) · [CWY II, determinant vertex and uniqueness, §§4 and 6](https://arxiv.org/abs/1802.01579)

In the determinant product the $j$th auxiliary line, $0\le j<N$, has argument $u+j\hbar$. Two adjacent auxiliary arguments differ by $-\hbar$. Their crossing after removing its scalar factor is $I-P$. By Yang–Baxter, the antisymmetrization of the outputs of the product kills an input symmetric in any adjacent pair. Indeed insert $(I-P)/2$ on that output pair, commute it across the other factors, then use Yang–Baxter to move $I-P$ to the inputs. The product consequently factors through $\bigwedge^N V$ and its action on the remaining $V$ is scalar by $\mathfrak{sl}_N$ invariance.

Use the standard basis with labels $0,\ldots,N-1$, and let $E_{ik}$ take the $k$th basis vector to the $i$th and kill the others. The block of a crossing with its scalar factor removed, input $i$ and output $k$, is $\delta^k{}_i I+\hbar E_{ik}/(u+j\hbar)$. Contract outputs with the alternating tensor, take ordered inputs $0,\ldots,N-1$, and act on the last basis vector of the remaining $V$. The last block kills this vector unless its output is $N-1$. All preceding outputs are then forced to equal their inputs, since an off-diagonal block kills the last vector. The resulting determinant contraction is $1+\hbar/[u+(N-1)\hbar]$. Restoring the scalar factors gives

$$
\prod_{j=0}^{N-1}A(u+j\hbar)=\frac{u+(N-1)\hbar}{u+N\hbar},
\qquad
\frac{A(u+N\hbar)}{A(u)}
=\frac{(u+N\hbar)^2}{(u+(N-1)\hbar)(u+(N+1)\hbar)} .
$$

The first equation determines each coefficient of the formal series for $\log A$ from lower orders, with diagonal coefficient $N$. In the second equation set $x=\hbar/u$. Its logarithm has right side $-\log(1-x^2/(1+Nx)^2)$. Matching powers $x^2,x^3,x^4$ in turn gives

$$
[x]\log A=-\frac1N,\qquad [x^2]\log A=\frac12,\qquad
[x^3]\log A=-\frac{N^2+1}{6N}.
$$

Here $[x^j]$ extracts the indicated coefficient. Adding $\log(I+xP)$ gives the complete cubic quantum crossing under the stated assumptions, with $\alpha=N\theta/(2\pi)$ the shift in units of $\hbar$,

$$
z^3[\hbar^3]R(z,\theta)=
\alpha^2 c+\alpha c^2+\frac{c^3}{6}
+\frac{P}{3}-\frac{N^2+1}{6N}I .
$$

The [original-propagator calculation](cubic-trace.md) recovers the trace of this matrix at every angle. Combining that trace with the ratio $B/A$ imposed by the quantum Yang–Baxter condition also determines the quantum cubic matrix. The ratio is not an independently integrated identity for the ordinary line. The [full ordinary calculation](individual-bulk/remaining_topologies.md) gives instead

$$
z^3[\hbar^3](R-R_{\rm bare})=
\left(\frac{N^2}{36}+\frac{N^2}{12\pi^2}+\frac16\right)c.
$$

Since $\operatorname{Tr}c=0$, the earlier full trace cannot detect this difference. The same ordinary calculation supplies a nonzero order-$\hbar^4$ Yang–Baxter defect, so the additional quantum-line terms cannot be dropped.

## The nearly parallel exchanges

In the single-exchange plane $(x_1,y_1)=(s-t\cos\theta,-t\sin\theta)$ the measure multiplied by $z$ is the radial probability density $|z|^2/[\pi(x_1^2+y_1^2+|z|^2)^2]$. Multiplying the two endpoint coordinates by $\sin\theta$ gives $x_1\sin\theta-y_1\cos\theta$ and $-y_1$. Take independent copies, one per exchange. At $\theta\downarrow0$ the two rankings agree almost surely, since distinct copies have distinct $y_1$ almost surely. At $\theta\uparrow\pi$ the rankings are opposite. The ordering indicators are bounded by one in a fixed product probability measure, so both limits pass through every finite exchange integral. The two limits concern transverse crossings approaching parallel directions.

Write $L$ for the sum of diagrams made solely of exchanges. At the first endpoint the ordered chamber has mass $1/n!$ at order $n$ and color $c^n$. At the other endpoint transpose in the second tensor factor, denoted by $t_2$ in the standard basis. This reverses the second color word. The operator $P^{t_2}$ sends a matrix to its trace times the identity under $V\otimes V^*=\operatorname{End}(V)$ and satisfies $(P^{t_2})^2=NP^{t_2}$. With $x=\hbar/z$ this gives coefficientwise

$$
L(z,0^+)=e^{xc},\qquad
L(z,\pi^-)=e^{-x/N}\left(I+\frac{e^{Nx}-1}{N}P\right).
$$

In particular $z^3[\hbar^3](R-L)(z,0^+)=P/3-(N^2+1)I/(6N)$ for the conditional quantum crossing. Its eigenvalues on $\operatorname{Sym}^2V$ and $\bigwedge^2 V$ differ by $2/3$. The traced part comes from a single interacting topology with its own finite-angle integral. The complete ordinary interacting contribution is obtained by subtracting the displayed quantum-minus-ordinary term; the individual ordinary chambers are given in [the two-vertex calculation](individual-bulk/two_vertex.md).

Run the unprojected determinant contraction, formal scalar identities, spectral shift and ordered-color checks from the repository root.

~~~sh
python3 explore/line-defects/4d-cs-crossing/fusion.py
~~~
