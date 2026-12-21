# The abelian current levels determine the magnetic splitting

On the [equal-radius product](ads.md) let $\omega_i=\sigma_i/(4\pi L^2)$ have integral one over sphere $i$. The membrane coupling fixes $T_{\mathrm{M2}} A_3$ to contain $A^i\wedge\omega_i$ for the four abelian connections $A^i$. Their gauge periods are $2\pi$. Use the eleven-dimensional Chern–Simons action on a filling with the boundary orientation. The part quadratic in the gauge curvatures is
$$
 -\frac{2\pi}{6}\int\left(\frac{T_{\mathrm{M2}}G_4}{2\pi}\right)^3
 \ \supset\ -\frac1{4\pi}\int dA^i\wedge dA^j
 \int_{(S^2)^4}\omega_i\wedge\omega_j\wedge\frac{T_{\mathrm{M2}}F}{2\pi}.
$$
Here $F$ is the internal flux. The factor three comes from choosing the background leg. The term linear in $A_3$ cannot shift these quadratic levels. The internal pairing reads off the complementary period. With $K_{ij}A^i\wedge dA^j/(4\pi)$ on the boundary, the level matrix is
$$
 K=\begin{pmatrix}
 0&-m&-n&p\\
 -m&0&-p&-n\\
 -n&-p&0&-m\\
 p&-n&-m&0
 \end{pmatrix}.
$$
In the sphere basis the Maxwell metric below supplies the identity pairing. Matrix multiplication gives
$$
 K^2=2p^2 I+2mn
 \begin{pmatrix}0&0&0&1\\0&0&1&0\\0&1&0&0\\1&0&0&0\end{pmatrix},
 \qquad
 \det(\lambda I-K)=(\lambda^2-2p^2)^2-4m^2n^2 .
$$
It has signature $(2,2)$. Thus
$$
 \frac{m^2n^2}{p^4}=1-\frac{\det K}{4p^4},
 \qquad
 \delta c=\frac{\sqrt3\,p}{32}\left[
 20+132\left(1-\frac{\det K}{4p^4}\right)
 -81\left(1-\frac{\det K}{4p^4}\right)^2\right].
$$
The homogeneous scalar bound is $36\det K\le133p^4$, since the product of the two squared fractions must be at least $11/144$. This relates the discrete current pairing to the gravitational correction in this family.

## Integral form and propagating modes

For primitive periods the gcd of entries is one. The principal minors of size two include $-m^2,-n^2,-p^2$. The entries of the adjugate are, up to signs, $2m^3,2n^3,2p^3,2mnp$. Hence the successive determinantal divisors are $1,1,2,4(p^4-m^2n^2)$. For $d=\gcd(m,n)$ the Smith entries are
$$
 d,\quad d,\quad 2d,\quad \frac{2(p^4-m^2n^2)}{d^3}.
$$
At $p=65$ the two flux pairs $(33,56)$ and $(39,52)$ give $(1,1,2,28871042)$ and $(13,13,26,12506)$. This is the lattice of the classical abelian level pairing. Additional charged states and quantum shifts are separate questions.

The leading Maxwell term is $-1/(2e^2)$ times the form inner product. Since the internal harmonic forms are orthogonal with equal norm,
$$
 \frac1{e^2}=\frac{(4\pi L^2)^2}{2\kappa_{11}^2 T_{\mathrm{M2}}^2}
 =\frac{L^4}{\pi^2\ell_p^3}.
$$
At linear order these vectors do not source the Einstein equation because the fluctuating four-form has two external legs and the background has none. Diagonalizing with respect to this kinetic metric gives the two squared masses, each occurring for both signs of helicity,
$$
 \frac{L^2 e^4}{4\pi^2}(2p^2\pm2mn)=6\left(1\pm\frac{mn}{p^2}\right).
$$

[Symbolic minors and 424 integer checks](levels.log)

~~~sh
python3 -B levels.py | cmp - levels.log
~~~
