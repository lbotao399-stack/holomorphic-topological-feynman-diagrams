# One-disk signs at all descendant levels

Keep the [left odd derivative and first-disk factors](sphere.md). The free closed variation is $Q_{\rm free}\mu=t\partial_\Omega\mu$. For an ordinary rank-$k$ polyvector $x$ and a coefficient $\lambda$ of parity $k$,
$$
 \partial_\Omega(\lambda x)=(-1)^k\lambda\operatorname{div}x .
$$
Here $\operatorname{div}$ on an ordinary plane wave of momentum $q$ contracts its first vector slot against $q$. Thus for the complementary component $B=\iota_\mu\Omega$ in the fixed even coordinate frame the free variation is $-t\,dB$ with coefficientwise exterior differentiation, since $d\iota_x\Omega=(-1)^{k-1}\iota_{\operatorname{div}x}\Omega$. No change of degrees is made.

## Ordered operation

Use the simplex of [Costello–Li, Definition 3.1.3](https://arxiv.org/pdf/1505.06703#page=32) at descendant level $l$. There are $m=k+2l$ arguments of momenta $p_1,\ldots,p_m$ after the spectator $p_0$. Put $\phi_0=0$, $\phi_{m+1}=1$ and
$$
 \eta=\sum_{\substack{1\le j\le m\\\text{ordered marks}}}
      (\phi_{j+1}-\phi_j)d\phi_j,\qquad
 \omega=-d\eta,\qquad
 A=\sum_{\substack{1\le j\le m\\\text{ordered marks}}}p_j\,d\phi_j+q\eta .
$$
Here $\eta$ is the simplex one-form. The polyvector generators carry coordinate subscripts. The ordered operation of [the descendant calculation](../../../../type-i/README.md#arbitrary-first-disk-descendants) is
$$
 U_{k,l}(x)=\frac1{k!}\int_{0<\phi_1<\cdots<\phi_m<1}
                  \omega^l\,x(A,\ldots,A).
$$
The angle factors multiply by the exterior product. Under cyclic rotation the first sum in $A$ gains $q\,d\phi_1$ by momentum conservation, $\eta$ loses $d\phi_1$, and the coordinate Jacobian is $(-1)^m$. This proves the cyclic sign, including the term depending on $q$.

Each choice of $k$ arguments for $x$ has coefficient $l!/m!$ if the complementary consecutive blocks all have even length, zero otherwise. Indeed $\omega$ pairs adjacent marks. In the term with $q$ in the first slot, choose $k-1$ arguments instead. Exactly one complementary block must have odd length $2a+1$. If $h$ arguments precede that block, the coefficient is
$$
            (-1)^h(a+1)\frac{l!}{(m+1)!}.
$$
There are $a+1$ eligible positions for $q\eta$, each with a single simplex gap of integral $1/(m+1)!$. Moving that one-form past the $h$ chosen arguments gives the sign.

For the ordinary Hochschild differential $b$, a product of these ordered unary operations differentiates by the graded product rule. A derivative slot has zero differential. An identity slot is replaced by multiplication of two adjacent arguments. The alternating contributions cancel on each even block. On the unique odd block the sign is $(-1)^h$ and the block length becomes $2a+2$. In a resulting even-block pattern the sum of its block half-lengths is $l+1$. Thus
$$
 b U_{k,l}(x)=U_{k-1,l+1}(\operatorname{div} x),\qquad
 (l+1)\frac{l!}{(m+1)!}=\frac{(l+1)!}{(m+1)!}.
$$
The divergence of the inserted divergence vanishes. For $k=0$ the right side is zero.

## The Hamiltonian sign

Use the cyclic Hamiltonian of $d_{k,l}\lambda U_{k,l}$, with the spectator to the left of $\lambda$ and denominator $m+1$ as in [the primary calculation](sphere.md). Here $d_{k,0}=d_k$. For ordinary multiplication $M$, the Gerstenhaber convention gives $[M,U]_G=(-1)^{m-1}bU$. The variation of the open operation by $Q_0c=-c^2$ including the insertion into multiplication is therefore $-[M,U]_G=(-1)^k bU$. The free variation contributes $(-1)^k$ from the left odd derivative. The two terms cancel precisely with
$$
                   \boxed{d_{k-1,l+1}=-d_{k,l}}\qquad(1\le k\le5).
$$
In particular $d_{k,l}=(-1)^l d_{k+l}$ for $k+l\le5$. For $k+l>5$ the relation propagates from the rank-five descendant on that diagonal. The primary annulus does not fix those initial coefficients. The one-disk operation can use the source values there. The closed BV kernel uses only level zero, and the divergence correction there gives a second divergence in a closed sewing, hence zero.

As a direct check take a rank-one wave $\lambda X$ with odd $\lambda$. The divergence term in its action contains $\operatorname{tr}(c^2)=0$. In integrated notation
$$
 \begin{aligned}
 Q_0\left(\frac{d_1}{2}\operatorname{tr}(c\lambda X(c))\right)
 &=\frac{d_1}{2}\lambda\operatorname{tr}(c^2 X(c))
 =-\frac{d_1}{6}\lambda\operatorname{div}X\operatorname{tr}(c^3),\\
 Q_{\rm free}\left(\frac{d_{0,1}}6\operatorname{tr}(c\mu_{0,1}c^2)\right)
 &=-\frac{d_{0,1}}6\lambda\operatorname{div}X\operatorname{tr}(c^3).
 \end{aligned}
$$
Here $\mu_{0,1}$ is the scalar coefficient at level one, with free variation $-\lambda\operatorname{div}X$ on this input. The scalar simplex has volume $1/2$ and the cyclic denominator is three.

Run `python3 -IB onedisk.py | cmp - onedisk.log` to compare the block formula with [the source implementation](../../../../type-i/descendant_disk.py) and check the two rank-one signs directly.

Independent AI calculation by Codex m5_sign_audit, 2026-12-21.
