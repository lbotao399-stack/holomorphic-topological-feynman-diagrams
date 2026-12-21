# Magnetic sources on the separated E-string tensor branch

Take the circle holonomy of [Hwang et al., (3.64)–(3.65)](https://arxiv.org/pdf/1406.6793). It preserves the $\mathfrak{so}(16)$ algebra in $\mathfrak e_8$. The circle description of [Ohmori et al., §2.4](https://arxiv.org/pdf/1408.5572) has gauge group $USp(2Q)$, eight fundamental hypers and one antisymmetric hyper including its singlet. Keep finite circle coupling and zero additional real masses. Order the normal displacements as $0<\phi_1<\cdots<\phi_Q$.

For anti-Hermitian curvatures divided by $2\pi$, the adjoint and chiral spinor in $248=120+128$ have quadratic traces $14$ and $16$ times the vector trace. Indeed the roots of $D_8$ have squared entries summing to $28$ per Cartan axis, and the spinor has $128/4=32$, against $2$ for the vector. Mixed entries vanish by sign symmetry. Hence
$$
 \operatorname{Tr}F^2=\frac{\operatorname{tr}_{248}F^2}{30}
 =\operatorname{tr}_{16}F^2.
$$
Here $F$ is the flavour curvature. For the two normal factors $SU(2)_L$ and $SU(2)_R$, $c_2=\operatorname{tr}_2F^2/2$ on each. Use [Ohmori, Shimizu and Tachikawa, (1.2)–(1.4)](https://arxiv.org/pdf/1404.3887) for the oriented normal bundle $N$ and tangent bundle $T$,
$$
 \begin{aligned}
 \chi_4(N)&=c_2(L)-c_2(R),&
 p_1(N)&=-2(c_2(L)+c_2(R)),&
 p_2(N)&=\chi_4(N)^2,\\
 I_4&=\frac{\operatorname{Tr}F^2+p_1(T)+p_1(N)}4,&
 I_8&=\frac{p_2(N)+p_2(T)}{48}-\frac{(p_1(N)-p_1(T))^2}{192}.
 \end{aligned}
$$

## Signed weights

In [Ohmori et al., (2.5)–(2.10)](https://arxiv.org/pdf/1408.5572) a Dirac fermion of real mass $m$, integral charge $q$ and background representation $\rho$ contributes to the coefficient of $A$ in $S_{\rm CS}/(2\pi)$
$$
 \frac{q\,\operatorname{sgn}(m)}2
 \left(\frac{\operatorname{tr}_\rho F^2}2+
       \frac{\dim\rho}{24}p_1(T)\right).
$$
Check the sign using [Bonetti, Grimm and Hohenegger, Table 2.2 and (3.1)](https://arxiv.org/pdf/1302.2918). In ordinary real gauge potentials the fermion coefficients are $-q^3\operatorname{sgn}(m)/(48\pi^2)$ and $-q\operatorname{sgn}(m)/(384\pi^2)$. Polarizing the first gives three equal terms modulo an exact form. For unit background charge the displayed rule gives $-1/(4(2\pi)^2)=-3/(48\pi^2)$ and $-1/(96(2\pi)^2)=-1/(384\pi^2)$ after removing $q\operatorname{sgn}(m)$. The doublet carries $2p_1(T)/24$ inside the bracket as in (2.17). The two gravitational terms in (2.11) cancel.

Let $e_i$ be the unit charge of the $i$th brane. In the orthonormal brane basis the coefficient of $A_i$ is $dH_i$. The weights of the fundamental are $\pm e_i$. The adjoint is its symmetric square and the antisymmetric hyper its exterior square. Each square has $Q$ zero weights. For each signed nonzero weight $w$, the vector fermion has mass $-w\cdot\phi$ and the hyper fermion $+w\cdot\phi$. The symplectic reality factor $1/2$ combines with the sum over $w,-w$ to give the Dirac rule once per positive weight. The eight fundamentals constitute one half-hyper in $(2Q,16)$.

For $j>i$ both $e_j+e_i$ and $e_j-e_i$ are positive. The resulting contributions to the source vector are
$$
 \begin{aligned}
 e_i\quad &\text{fundamentals}&&
 +\frac{e_i}{2}\left(\frac{\operatorname{Tr}F^2}{2}+\frac{16p_1(T)}{24}\right),\\
 2e_i\quad &\text{vector}&&
 -e_i\left(c_2(R)+\frac{2p_1(T)}{24}\right),\\
 w=e_j\pm e_i\quad &\text{antisymmetric and vector}&&
 \frac w2\left(c_2(L)+\frac{2p_1(T)}{24}-c_2(R)-\frac{2p_1(T)}{24}\right).
 \end{aligned}
$$
The two short weights together contribute $e_j\chi_4(N)$. For purely dynamical cubic terms the short weights cancel in pairs of multiplets and the remaining coefficient on each axis is $8\cdot1^3-2^3=0$. Thus
$$
 \boxed{\displaystyle dH_i=\frac{\operatorname{Tr}F^2+p_1(T)}4+
 (i-1)c_2(L)-i c_2(R)= I_4+\left(i-\tfrac12\right)\chi_4(N).}
$$
The first wall string measures $dH_1=(\operatorname{Tr}F^2+p_1(T))/4-c_2(R)$, and a string of charge $e_{i+1}-e_i$ measures $\chi_4(N)$. The diagonal sum is $Q(I_4+Q\chi_4(N)/2)$ as in (2.17).

## Full anomaly

The tensor and hyper on one separated brane have indices [Ohmori et al., (A.4) and (2.22)](https://arxiv.org/pdf/1408.5572)
$$
 \begin{aligned}
 I^{\rm tensor}&=\frac{23p_1(T)^2-116p_2(T)}{5760}
      +\frac{c_2(R)p_1(T)}{48}+\frac{c_2(R)^2}{24},\\
 I^{\rm free}&=\frac{7p_1(T)^2-4p_2(T)}{5760}
      +\frac{c_2(L)p_1(T)}{48}+\frac{c_2(L)^2}{24},\\
 I^{\rm tensor}+I^{\rm free}&=\frac{\chi_4(N)^2}{24}-I_8 .
 \end{aligned}
$$
The $Q$ half-integers $i-1/2$ have sum $Q^2/2$ and sum of squares $Q(4Q^2-1)/12$. Hence
$$
 \begin{aligned}
 \mathcal A_{E_8+\rm free}(Q)
 &=Q(I^{\rm tensor}+I^{\rm free})
 +\frac12\sum_{\substack{1\le i\le Q\\\mathrm{branes}}}(dH_i)^2\\
 &=\frac{Q^3}{6}p_2(N)+\frac{Q^2}{2}\chi_4(N)I_4+
 Q\left(\frac12 I_4^2-I_8\right).
 \end{aligned}
$$
This is [the inflow result (1.1)](https://arxiv.org/pdf/1404.3887). Subtract $I^{\rm free}$ once for the interacting theory. At $Q=1$ the remainder is $I^{\rm tensor}+\tfrac12[(\operatorname{Tr}F^2+p_1(T))/4-c_2(R)]^2$ and is independent of $c_2(L)$.

## A proper substack

Leave $m>0$ branes on the wall and move $s=Q-m>0$ together to one positive displacement. The unbroken gauge algebra is $\mathfrak{usp}(2m)\oplus\mathfrak u(s)$. Keep the massless states. Among short weights internal to the moving stack only $e_i+e_j$ is massive. It contributes $\chi_4(N)$ to the diagonal coefficient per unordered pair. Each wall–stack pair gives two massive short weights and contributes $\chi_4(N)$. Including fundamentals and long roots gives
$$
 s\left(I_4+\tfrac12\chi_4(N)\right)+
 \left(\frac{s(s-1)}2+ms\right)\chi_4(N)
 =s\left[I_4+\left(m+\frac s2\right)\chi_4(N)\right].
$$
The diagonal direction has squared length $s$. The stack of $s$ bulk five-branes has index $s^3p_2(N)/24-s I_8$ by [Ohmori et al., (2.15)](https://arxiv.org/pdf/1408.5572). Therefore
$$
 \mathcal A_{E_8+\rm free}(Q)-\mathcal A_{E_8+\rm free}(m)
 -\left(\frac{s^3}{24}p_2(N)-s I_8\right)
 =\frac{s}{2}\left[I_4+\left(m+\frac s2\right)\chi_4(N)\right]^2.
$$
For several positive stacks, each has this source with $m$ equal to the number of branes strictly closer to the wall. The identities telescope. For example, with $2$ on the wall and successively $3,2$ moving, the sources are $I_4+7\chi_4(N)/2$ and $I_4+6\chi_4(N)$ with squared lengths $3$ and $2$.

## Range of the mass calculation

The [mass formula (2.22) and §4 of Intriligator, Morrison and Seiberg](https://arxiv.org/pdf/hep-th/9702198) give $w\cdot\phi+m_f$ for a hyper of additional real mass $m_f$. On the flavour Cartan the above signs persist for $|m_f|<\phi_1$ for every fundamental and $|m_A|<\min_{j>i}(\phi_j-\phi_i)$ for the antisymmetric when $Q>1$. At equality a charged state becomes massless. Beyond it the signs must be recomputed. The eight-flavour theory with one antisymmetric has vanishing cubic prepotential in (4.1), so taking the inverse bare coupling to zero would also remove the metric in (4.2). The finite-circle calculation uses the specified holonomy and the background Chern–Simons convention of (2.9). It tests local anomaly polynomials.

[Signed-weight replay](usp.py) · [Exact checks](usp.log).
