# The first nonlinear Yangian bracket and the planar projection

## Which algebra

[Gaiotto and Rapčák](https://arxiv.org/pdf/2012.04118v1), (1.23)–(1.25), (2.1)–(2.6) and §4, use the one-shifted affine Yangian of $\mathfrak{gl}_1$ for line defects in twisted five-dimensional theory. Their map to the $W_\infty$ mode algebra sends the central generator $t_{0,0}$ to $\psi_1$. The deformation parameters obey
$$
 \epsilon_1+\epsilon_2+\epsilon_3=0,\qquad
 \sigma_2=\epsilon_1^2+\epsilon_1\epsilon_2+\epsilon_2^2,\qquad
 \sigma_3=\epsilon_1\epsilon_2\epsilon_3.
$$
The defining recursion starts from
$$
\begin{aligned}
 {}[t_{p,q},t_{r,s}]&=(ps-qr)t_{p+r-1,q+s-1}
 &&(p+q\le2),\\
 [t_{3,0},t_{0,n}]&=3n t_{2,n-1}
 +\tfrac14 n(n-1)(n-2)\sigma_2 t_{0,n-3}\\
 &\quad+\tfrac32\sigma_3
 \sum_{\substack{0\le j\le n-3\\\mathrm{mode\ splits}}}
 (j+1)(n-2-j)t_{0,j}t_{0,n-3-j}
 &&(n\ge3).
\end{aligned}
$$
[Gaiotto, Rapčák and Zhou](https://arxiv.org/pdf/2309.16929v3), Proposition 2.9.1 and (2.48), use the opposite sign for $\sigma_2$ and a compensating minus sign in the second relation. Their (2.10), Proposition 2.1.1 and Theorem 1 give the Poincaré–Birkhoff–Witt basis. With $\deg_F t_{p,q}=p+q+1$ and the parameters in filtration zero, commuting two generators lowers $F$. Thus the averaged symmetric products also form a basis by triangularity.

Write $t(x^p y^q)=t_{p,q}$ and extend linearly. The projection to symmetric words of length one fixes $t(1)=t_{0,0}$ and kills the algebra unit. In a single M2 representation $t_{0,0}=1/\epsilon_i$ and the plane bracket is the Weyl commutator with parameter $\epsilon_i$. That specialization mixes word lengths. The projections below instead descend to the quotient by $t_{0,0}=0$ on taking polynomials modulo constants, since multiplying by the central generator adds a symmetric constant factor.

## Exact first nonlinear term

For a plane momentum $p$ put $T(p)=t(\exp(p_x x+p_y y))$. For $z=[p,q]=p_xq_y-p_yq_x$ define the Moyal series
$$
 m(z)=\frac{2\sinh(\sqrt{\sigma_2}\,z/2)}{\sqrt{\sigma_2}}.
$$
At $\sigma_3=0$ the bracket $m(z)T(p+q)$ satisfies the displayed relations by expansion. Write $Q(p,q)$ for the coefficient of $\sigma_3$ in $[T(p),T(q)]$ in the symmetric basis, with $X\odot Y=(XY+YX)/2$. Then
$$
 Q(p,q)=z\int_{0<u<v<1}m(uz)m((1-v)z)
 \,T(up+vq)\odot T((1-u)p+(1-v)q)\,du\,dv. \tag{1}
$$
Interchanging $p,q$ and replacing $(u,v)$ by $(1-v,1-u)$ gives skew symmetry. The expression starts at third degree in each input. For the $t_{3,0}$ relation only $z^3 u(1-v)$ contributes. Let $k=n-3-j$. For the ordered assignment of $j,k$ to the two outputs the integral is
$$
 \frac{3!n!}{j!k!}
 \int_0^1 \frac{v^{j+2}(1-v)^{k+1}}2\,dv
 =\frac{3(j+1)(j+2)(k+1)}{n+1}.
$$
The longitudinal outputs commute. Averaging the two assignments gives
$$
 \frac{3(j+1)(k+1)}{2(n+1)}
 \big((j+2)+(k+2)\big)=\frac32(j+1)(k+1).
$$

To check Jacobi at first order, let $P=p+q+r$, $b=P-a$ and write $m(a,r)=m([a,r])$ in this calculation. Denote by $[x,y,z]$ the oriented triangle of integration in $a$ with those vertices. All integrands share the factor $T(a)\odot T(b)$. Formula (1) uses $-[0,q,p+q]$ because $[q,p+q]=-[p,q]$. The three contributions to $[[T(p),T(q)],T(r)]$ after removing the common minus sign are
$$
\begin{aligned}
 &m(p,q)m(a,r)m(p+q,b)[0,r,P],\\
 &m(a,q)m(p,b-r)m(b,r)[0,q,p+q],\\
 &m(a,r)m(a-r,q)m(p,b)[r,q+r,P].
\end{aligned}
$$
In the cyclic sum replace $(p,q,r)$ by $(q,r,p)$ in the second line. Its coefficient is then the negative of the third. Their triangles combine by
$$
 [r,q+r,P]-[0,r,q+r]=[0,q+r,P]-[0,r,P].
$$
Using $b=p+q-(a-r)$, the addition formula gives
$$
 m(a-r,q)m(p,b)-m(a-r,p)m(q,b)=m(p,q)m(p+q,b).
$$
Thus the surviving coefficient on $[0,r,P]$ is $-m(a,r)m(a-r,p)m(q,b)$. On $[0,q+r,P]$ the change $a\leftrightarrow b$ reverses the vertex order to $-[0,p,P]$ and the coefficient becomes $-m(a,p)m(a-p,q)m(r,b)$. The two cyclic sums cancel. This proves (1) by the defining recursion. Indeed the two quadratic generators supply the mixed modes and, for $n\ge4$,
$$
 t_{n,0}=\tfrac13[t_{3,0},t_{n-2,1}]
        =\tfrac1{n-1}[t_{n-1,0},t_{2,1}].
$$
For the first identity, apply $\operatorname{ad}_{t_{2,0}}^{n-2}$ to the seed with mode $n-1$. Both corrections have total second coordinate $n-4$ and vanish after raising. The first recursion, Jacobi and Leibniz now give an ordered expression for $[t_{p,q},t_{r,s}]$. By induction each term at $\sigma_2^i\sigma_3^j$ has length $1+j$ and total exponents $(p+r-1-2i-2j,q+s-1-2i-2j)$. Indeed a commutator replaces one letter and the exponent losses add, with the outer generator identity restoring one power of each coordinate. Thus a correction requires $q+s\ge3$, proving the second identity.

## Equivariant projections

Write $P^d(f,g)$ here for the order-$d$ Poisson bidifferential, obtained by applying $(\partial_x\otimes\partial_y-\partial_y\otimes\partial_x)^d$ to $f\otimes g$ and multiplying. On exponentials it multiplies the exponential of the sum by $[p,q]^d$. For even $d$ it is symmetric. Applying it to the two outputs of (1) introduces $(v-u)^d z^d$. For nonnegative $i,j$ with $i\le j$ the simplex moment is
$$
 \int_{0<u<v<1} u^{2i+1}(1-v)^{2j-2i+1}(v-u)^d\,du\,dv
 =\frac{(2i+1)!(2j-2i+1)!d!}{(d+2j+4)!}.
$$
The factorials cancel the two Moyal denominators. Each of the $j+1$ splits contributes equally. Suppressing the common exponential, the result at $\sigma_2^j$ is
$$
 \frac{(j+1)d!}{4^j(d+2j+4)!}\,z^{d+2j+3}. \tag{2}
$$

Keep the identity on generators and kill the unit and symmetric words of length at least three. On words of length two take the projection
$$
 t(f)\odot t(g)\longmapsto
 u\sigma_3 t(P^4(f,g))+v\sigma_2\sigma_3 t(P^6(f,g))
$$
with free scalar coefficients $u,v$. This commutes with translations and $SL_2$ because the generators of degrees one and two act by derivations on symmetric words and preserve the constant Poisson tensor. Both shifts strictly lower $F$ and preserve the homogeneous bidegrees
$$
 \deg t_{p,q}=(p-1,q-1),\qquad
 \deg\sigma_2=(2,2),\qquad \deg\sigma_3=(3,3).
$$
More generally $\sigma_3\sigma_2^h P^{4+2h}$ has these same properties for $h\ge0$. By (2) its first effect is a nonzero change to the $\sigma_3^2\sigma_2^h$ coefficient at order $3+h$. These are linear projections. No compatibility with the full Yangian action, coproduct or bulk heat prescription is assumed.

## Linear coefficients

Translation covariance forces the projected exponential bracket to be an exponential of $p+q$ times a scalar. By $SL_2$ invariance and skew symmetry the scalar is an odd series in $z$. The bidegrees force $2k=2i+3j$ for a term $\sigma_2^i\sigma_3^j z^{2k+1}$. Consequently $j\le2$ through $k=4$. For $d=2k+1$ divide the coefficient of $t_{0,0}$ in $[t_{d,0},t_{0,d}]$ by $(d!)^2$.

For the symmetric projection $u=v=0$, the two contributions with $j=2$ are
$$
 \frac{7/2}{(7!)^2}=\frac1{7257600},\qquad
 \frac{1098/5}{(9!)^2}=\frac{61}{36578304000}.
$$
[The replay](yangian.py) uses both displayed recursions for $t_{n,0}$. The first expands ordered words and subtracts their permutation averages by adjacent commutators. The second recurses on symmetric words using
$$
 (X\odot Y)\odot Z-\operatorname{Sym}_3(X,Y,Z)
 =\frac{[X,[Y,Z]]+[Y,[X,Z]]}{12},
$$
where $\operatorname{Sym}_3$ averages all six orders. This identity enters with $\sigma_3^2$, so the two inner brackets use the Moyal series. Further adjoint actions at zero power of $\sigma_3$ preserve symmetric length. The two methods also agree on 24 noncentral pairs, including mixed modes. Direct integration of (1) recovers all 530 ordered quadratic coefficients tested on the pure powers.

Adding (2) gives the projected coefficients of $z^{2k+1}$,
$$
\begin{aligned}
 A_0&=1,\qquad A_1=\sigma_2/24,\qquad A_2=\sigma_2^2/1920,\\
 A_3&=\frac{\sigma_2^3}{322560}
 +\left(\frac1{7257600}+\frac u{1680}\right)\sigma_3^2,\\
 A_4&=\frac{\sigma_2^4}{92897280}
 +\left(\frac{61}{36578304000}+\frac u{302400}+\frac v{5040}\right)\sigma_2\sigma_3^2 .
\end{aligned}
$$

## Comparison with the heat coefficient

Compare the coefficients after stripping $(\lambda g)^k$ at order $k$ from the [planar bracket](README.md). The three Yangian parameters here belong to the cited presentation. The single Moyal parameter in (2) of the planar calculation is matched through $\sigma_2$, with the order parameter restored. Assume the three $\epsilon_i$ equal the eigenvalues of the traceless transverse matrix $M$ times a common scalar $c$. Then $A_1=-\operatorname{tr}(M^2)/2$ fixes $c^2=-24$ and
$$
 \sigma_2=24 A_1,\qquad
 \sigma_3^2=c^6(\det M)^2=-1536(\operatorname{tr}M^3)^2.
$$
On $\operatorname{tr}M^3=0$ all these projections give $A_2=3A_1^2/10$, $A_3=3A_1^3/70$, $A_4=A_1^4/280$. Off that locus the symmetric projection gives $-1/4725=-143/675675$ for the squared cubic trace at order three. Matching the heat coefficient fixes
$$
 -\frac{143}{675675}-\frac{32}{35}u=-\frac{323}{675675},
 \qquad u=\frac1{3432}=\binom{14}{7}^{-1}.
$$
It leaves
$$
 A_4=\frac{A_1^4}{280}
 -\left(\frac{13763}{141891750}+\frac{256}{35}v\right) A_1(\operatorname{tr}M^3)^2 .
$$
If instead one fixes $u=v=0$ and normalizes $\sigma_3$ independently of the common eigenvalue scaling, the purely symmetric ratio is
$$
 A_4-\frac{A_1^4}{280}
 =\frac{61}{210} A_1\left(A_3-\frac{3A_1^3}{70}\right).
$$
The [fourth-order heat insertion](marked.md) gives a different ratio,
$$
 \frac{6200209/45831035250}{323/675675}
 =\frac{6200209}{21909090}\ne\frac{61}{210}.
$$
Thus even the independently rescaled symmetric projection fails. In the two-parameter family with common scaling the fourth-order coefficient instead requires
$$
 \frac{256}{35}v=\frac{6200209}{45831035250}-\frac{13763}{141891750}
 =\frac{8356}{218243025},
 \qquad v=\frac{2089}{399072960}.
$$
This determines the projection through these two terms from the bulk integrals. The freedom in (2) prevents using the Yangian relations alone to predict the next bulk term. The [ordered Wilson interval](endpoint.md) fixes the missing terms from an independent prescription, without fitting the two parameters. Its first seven coefficients agree with the soft integrals.

Run `python3 -IS yangian.py` and compare with [the recorded output](yangian.log).
