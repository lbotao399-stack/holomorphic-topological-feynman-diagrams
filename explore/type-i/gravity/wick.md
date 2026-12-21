# The relative sign in the heterotic bracket

Use [Costello–Williams v1, (1)–(3), (11)–(13), (22)–(23)](https://arxiv.org/pdf/2110.14616v1#page=3). In the orthonormal fermion frame contract the skew matrix entries in (13) to obtain the scalar current $\tfrac12\alpha_{ij}\psi^i\psi^j$. The trace $\operatorname{tr}$ is the ordinary defining trace as in (43). Let $s$ denote the common simple-pole residue of $\beta_i(z)\gamma^i(0)$ for a single fixed component, $\psi^i(z)\psi^i(0)$ for a single fixed fermion and $b(z)c(0)$. Literal translation of the displayed $(0,z)$ OPEs to $(z,0)$ gives $s=-1$. Reading the displayed signs as contour-ordered residues gives $s=+1$. Keep the same ordering in the descent.

## Two Wick contractions

The descent gives $s$. The ordinary vector and matrix commutators both have coefficient $s^2=1$. For vector fields $X,Y$ let $(JX)^i{}_j=\partial_j X^i$ and similarly for $Y$. The two bosonic contractions have opposite residues, so the double-pole numerator after descent is
$$
                  -s\,\operatorname{tr}(JX(\gamma(z))JY(\gamma(0))).
$$
For the fermions, denote the inverse frame metric by $\delta^{ij}$. The coefficient before the two current factors $1/2$ and before descent is
$$
   -\delta^{ik}\delta^{jl}+\delta^{il}\delta^{jk}
     \quad\text{on}\quad \psi^i\psi^j\psi^k\psi^l .
$$
The first pairing crosses one odd letter and the second crosses two. Skewness gives the double-pole numerator
$$
    \frac{s}{4}\alpha_{ij}(\gamma(z))\alpha'_{kl}(\gamma(0))
          (-\delta^{ik}\delta^{jl}+\delta^{il}\delta^{jk})
      =\frac{s}{2}\operatorname{tr}(\alpha(\gamma(z))\alpha'(\gamma(0))).
$$
The plus between the two pairings printed before [(34)](https://arxiv.org/pdf/2110.14616v1#page=10) would annihilate a skew tensor. Taylor expansion differentiates the first factor. Moving the derivative to the second modulo exact forms changes sign. The factor $1/2$ in (11) doubles the resulting one-form coefficients. Thus
$$
  [X,Y]_{\Omega^1/\mathrm{im}\,d}
     =2s[\operatorname{tr}(JX\,dJY)],\qquad
  [\alpha,\alpha']_{\Omega^1/\mathrm{im}\,d}
     =-s[\operatorname{tr}(\alpha\,d\alpha')].
$$
In particular the relative coefficient is $-2$ for either ordering. For $X=(w^2)^2\partial_1/2$, $Y=(w^1)^2\partial_2/2$, the vector trace is $w^2dw^1$. With $T=E_{12}-E_{21}$ in matrix units, $\alpha=w^2T$, $\alpha'=w^1T$, the gauge trace is $-2w^2dw^1$. The classes give the same two-form $2s\,dw^2\wedge dw^1$ after differentiation. Equal signs for the two coefficients in (25)–(26) fail this test.

## Type I comparison

In [(43), (57)](https://arxiv.org/pdf/2110.14616v1#page=18) the two relevant terms are $\tfrac12\int\mu^k\operatorname{tr}(A\partial_k A)$ and $b_2\int\mu^k\partial_i\mu^j\partial_k\partial_j\mu^i$. Varying $\mu$ on the left gives respectively
$$
     \tfrac12\operatorname{tr}(A\partial_k A),\qquad
     3b_2\partial_i\mu^j\partial_k\partial_j\mu^i .
$$
In the latter, varying the middle slot gives one odd interchange and one integration by parts. Varying the last gives two of each. Terms containing a divergence vanish. Polarizing the two remaining odd slots doubles both coefficients modulo exact forms. The common closed kernel (40) differentiates the two one-forms. Thus the ratio is $6b_2$.

Write $u$ for the scalar coefficient in (56). Using (58)–(60) and $\operatorname{Tr}_{\rm ad}(F^4)=24\operatorname{tr}(F^4)+3\operatorname{tr}(F^2)^2$ gives
$$
             \frac{3b_2}{4!}=24u,\qquad \frac{b_3}{2}=3u .
$$
The printed $u=1/576$ gives $(b_2,b_3)=(1/3,1/96)$. With ordinary Chern roots $x_i$ and $c_1=0$, the Todd factor on [p. 23](https://arxiv.org/pdf/2110.14616v1#page=23) instead gives
$$
 \log\frac{x}{1-e^{-x}}=\frac{x}{2}-\frac{x^2}{24}\pmod{x^3},\qquad
 \operatorname{Td}_2= -\frac1{24}\sum_{\substack{i=1,\ldots,5\\\mathrm{Chern\ roots}}}x_i^2
 =-\frac{\operatorname{ch}_2}{12}.
$$
Keeping the same curvature and trace conventions in the two characters gives $u=-1/576$, $(b_2,b_3)=(-1/3,-1/96)$ and $6b_2=-2$. This compares the local index coefficient in the source's matching equations. The [heat integral](README.md#integrating-the-currents) gives the same mixed-to-gauge ratio. In the repository's self-paired normalization both pure gauge and mixed terms carry the half in the wheel divisor.

Run `python3 -IB wick.py | cmp - wick.log` with SymPy. Independent AI calculation by Codex m5_sign_audit, 2026-12-21.
