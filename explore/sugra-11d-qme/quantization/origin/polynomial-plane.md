# Polynomial weight bound for the planar cohomology

Keep the [positive Hamiltonian algebra and weights](planar-ceiling.md). For every degree $h\ge2$,
$$
 \boxed{\quad w+2h\ \ge\ 30\,000 h^4(1+\log h)
       \quad\Longrightarrow\quad H^h(\mathfrak h_+)_{w}=0 .\quad} \tag{1}
$$
The same estimate holds on the full formal Hamiltonian fields with translations, relative to $\mathfrak{sl}_2$ or absolute. One can take the smaller threshold from (1) and [the first bound](planar-ceiling.md). Thus a nonzero global pencil test of positive normal index $R$, including a torsion test, requires
$$
            2T+12+2R<30\,000(6+2R)^4\big(1+\log(6+2R)\big).       \tag{2}
$$
This gives a restriction at every order. It does not rule out indices growing with the order. The constants below are chosen for simplicity.

## Weighted splitting of a Hamiltonian

Use the inner product, bracket and chain boundary $\partial$ of [the pair calculation](planar-ceiling.md#the-chain-laplacian). For a cutoff $K\ge16$, put $M=K+2$ and set
$$
 c_t=4^{-t}\binom{2t}t,\qquad
 \alpha_t=c_t\max(1-t/(K+1),0),\qquad b_q=q\alpha_{q-2}\quad(q\ge3).
$$
Modify the exterior derivation $\partial^*$ by multiplying its split into degrees $q,p$ by $b_q+b_p$. Call this new degree-one derivation $G$. It suffices to prove strict positivity of the Hermitian part of $\partial G+G\partial$: a representative killed by $\partial$ and $\partial^*$ would pair to zero.

Write $B=\sum_{t=1}^K\alpha_t$. Then
$$
 0\le b_q\le\sqrt K,\qquad
 B+1=\frac{(2K+1)(2K+3)}{3(K+1)}c_K,\qquad
 \tfrac23\sqrt K-1\le B\le\sqrt K .
$$
Indeed $1/(4t)\le c_t^2\le1/(3t+1)$ for $t\ge1$ by induction, and the recurrence $c_{t+1}/c_t=(2t+1)/(2t+2)$ gives $\sum_{t=0}^K c_t=(2K+1)c_K$ and $\sum_{t=0}^K t c_t=K(2K+1)c_K/3$. The one-letter contribution on degree $m$ becomes
$$
              (m+2)m^2\sum_{t=1}^{m-3}\frac{\alpha_t}{m-t}.
$$
It is nonnegative and at least $m^2 B$ for $m\ge K+3$.

The remaining terms are pair operators as before. We will prove a lower bound for each pair of total degree $L$,
$$
                 -L^2-(48+14 H_L)L K^{3/2},\qquad
                 H_L=\sum_{i=1}^L\frac1i .                        \tag{3}
$$
Use the [highest-vector coordinates](planar-ceiling.md#the-pair-matrices). The input degrees are $m,j=L-m$, the output degrees $p,k=L-p$. For $p<m$ let $t=m-p$, $q=t+2$, $D_{pm}=\sqrt{m j p k}$, and fix the angular label $s$. Write
$$
 C=s(L-s+1),\qquad
 A_{pm}=\sqrt{\frac{(p)_s(j)_s}{(m)_s(k)_s}},\qquad
 E_{pm}=\frac{mk}{q}A_{pm}\left(1-\frac{q C}{p j}\right),
$$
using falling factorials. The split before fusion on this entry has weight $b_q+b_p$, on the transpose $b_q+b_j$. Thus the Hermitian part has zero diagonal in this term and entries
$$
             b_q E_{pm}+\frac{b_p+b_j}{2}E_{pm}\qquad(p<m)         \tag{4}
$$
and their transposes. Only at $s=1$ add the join followed by splitting, including the diagonal,
$$
                   \frac{L(L-2)^2}{4 D_{pm}}(b_m+b_j+b_p+b_k).
                                                                    \tag{5}
$$
Equations (4)–(5) use the same exterior decomposition as the unweighted calculation, since disjoint operations still cancel. We bound the first term of (4) separately.

## The terms with $q\le M$

For $s\ge2$ set $A'_{pm}=A_{pm}mk/(p j)$ and $x=tL/(mk)$. Then $1-x=p j/(mk)$ and $A'_{pm}\le(1-x)^{(s-2)/2}$ by the falling factorials. Also
$$
 A_{pm}=\prod_{i=p}^{m-1} r_i,\qquad
 r_i=\sqrt{1-\frac C{a_i}},\qquad a_i=(i+1)(L-i).                 \tag{6}
$$
This follows by telescoping two products. On the allowed interval every $r_i$ needed here is real. The first term of (4) equals $\alpha_t Y_{pm}$ with
$$
                      Y_{pm}=mk A_{pm}-(t+2)C A'_{pm}.
$$

Take all integer intervals of length $K+1$ meeting the allowed index set, counting partial intersections at its ends. On each intersection use the matrix with entries $c_tY_{pm}$ off the diagonal. Adding these matrices after extension by zero and dividing by $K+1$ gives exactly the desired matrix: each pair occurs in $(K+1-t)_+$ intervals.

On an interval with at least two points set $a$ equal to the largest $a_i$ among consecutive pairs of points, and $r=\sqrt{1-C/a}$. Compare $Y_{pm}$ with
$$
                        r^t(a-(t+2)C).
$$
First $|mk-a|\le LK$ since $mk-a_p=(t-1)(L-p)$ and $a_i$ varies by at most $LK$ on the interval. Also
$$
 (t+2)C(A'_{pm}-A_{pm})
       \le 3tL\, s x(1-x)^{(s-2)/2}\le 6 t L .
$$
Here $A_{pm}=(1-x)A'_{pm}$ and the maximum in $x$ is attained at $2/s$. Hence replacing $Y_{pm}$ by $A_{pm}(a-(t+2)C)$ costs at most $7LK$ per entry.

For the second replacement $A_{pm}\le r^t$. If $a<2LK$, use $(t+2)(1-r^2)r^t\le2$ to bound the error by $3a$. Otherwise
$$
 r^2-r_i^2\le 2(1-r^2)LK/a.
$$
For $t\ge2$ telescope the product (6), bounding $r-r_i$ by $(r^2-r_i^2)/r$ when $r>0$. The error after multiplication by $|a-(t+2)C|$ is at most
$$
 2LK\,t(1-r^2)r^{t-2}\max(1,(t+2)(1-r^2))\le16LK.
$$
Indeed for $u=1-r^2$ the maxima of $tu(1-u)^{(t-2)/2}$ and $t(t+2)u^2(1-u)^{(t-2)/2}$ are at most two and eight. For the second use $u=4/(t+2)$ and $(1-u)^{(t-2)/2}\le\exp(-2(t-2)/(t+2))$ at $t>2$. At $r=0$ the product is already zero. For $t=1$ use $|r-r_i|\le\sqrt{2LK/a}$, so the error is at most $2\sqrt{2aLK}\le2\sqrt{L^3K}$ since $a\le(L+1)^2/4$ and $L\ge6$. Thus the total error after averaging is bounded in absolute row sum by
$$
           46 LK B +2\sqrt{L^3K}
                         \le 46 LK^{3/2}+L^2/4+4LK .              \tag{7}
$$
Here the isolated $t=1$ error uses the two adjacent entries and $c_1=1/2$.

For the constant-coefficient matrix left on the interval, use the Fourier series with $z=r e^{i\theta}$ and $P=(1-z)^{-1/2}$:
$$
 \sum_{t\ge1} c_t z^t\big(1-(t+2)(1-r^2)\big)
          =\frac{3r^2-1}{2}P-\frac{1-r^2}{2}P^3-(2r^2-1).
$$
The real part is at least $-3/2$. Indeed $\operatorname{Re}P^3\le\operatorname{Re}P/(1-r)$ by $\cos(3\phi)\le\cos\phi$ for $\phi=\arg P$ in $[-\pi/4,\pi/4]$. The negative of the real part is at most
$$
  (3r+2)\sqrt{1-r}/2+2r^2-1
       \le 1+\tfrac52 v-\tfrac72 v^2<3/2,\qquad v=\sqrt{1-r}.
$$
Integrating twice the real part against the squared modulus of a Fourier polynomial therefore bounds the interval matrix below by $-3a$. Each index occurs in $K+1$ intervals including the trivial intersections. Thus the same lower bound with $a$ replaced by $(L+1)^2/4$ applies after averaging. Together with (7) this gives $-L^2-48 L K^{3/2}$ at $s\ge2$.

For $s=0,1$ first use the matrix $\alpha_t D_{pm}$, positive semidefinite when the diagonal is included. Indeed $c_t$ is the average of $\cos^{2t}\theta$ on a circle, so $c_{|p-m|}$ is a positive semidefinite kernel. Multiplying by the interval overlap kernel above and by $D_{pm}$ preserves this property. Deleting the diagonal costs at most $L^2/4$. For $s=0$ the error has absolute entries bounded by $\alpha_t t L$ since $0\le mk-D_{pm}\le tL$. Its norm is at most $2LKB$.

For $s=1$ the error is $-L b_q\sqrt{mk/(p j)}$. Use the weighted absolute row sums with weights $\rho_m=1/\sqrt{m j}$, which bound the norm of a real symmetric matrix by diagonal similarity. At $p<m$ multiplication by $\rho_m/\rho_p$ gives the ratio $k/j=1+t/j$. For $m<p$ the ratio is $p/m=1+|p-m|/m$. Hence the error norm is at most $2L K^{3/2}(1+H_L)$.

## The terms with an input or output near the endpoint

It remains to bound the second term of (4) together with (5). At $p<m$ these entries of (4) require $p\le M$ or $j\le M$. Count also their transposes. At any fixed row $p$ one has
$$
                p k\sum_{\text{retained }m\ne p}|m-p|^{-1}
                                      \le4 ML H_L .                \tag{8}
$$
If $\min(p,k)\le2M$ this follows by the two harmonic sums. Otherwise the retained columns have $m\le M$ or $j\le M$, at distance at least $p/2$ or $k/2$ respectively.

At $s\ge3$, $|E_{pm}|\le 3D_{pm}/t$. In fact the first term $p j A'_{pm}/q$ is at most $D_{pm}/t$, and
$$
 C A'_{pm}\le sL(1-x)^{(s-2)/2}\le 3L\sqrt{1-x}/x=3D_{pm}/t
$$
by maximizing $s x(1-x)^{(s-3)/2}$. The terms have opposite signs. Using $D_{pm}\rho_m/\rho_p=p k$, (8) gives norm at most $12 ML\sqrt K H_L$.

At $s=0,2$ write respectively
$$
 E_{pm}=\frac{p j-2L}{q}+L,\qquad
 E_{pm}=\frac{p j A'_{pm}}{q}-C A'_{pm}.
$$
The terms divided by $q$ give an ordinary row bound $2 ML\sqrt K H_L$. In the remaining terms set $g_p=1$ at $s=0$ and $g_p=\sqrt{(1-1/p)/(1-1/k)}$ at $s=2$, so $A'_{pm}=g_p/g_m$ in the latter case. Use the matrix $b_p(g_p/g_m){\bf1}_{p<m}$, its transpose and their two reflections. Their sum times $L/2$ or $-C/2$ gives the remaining contribution. On antisymmetric vectors the first of these matrices may be replaced in the quadratic form by
$$
            b_p g_p\big((g_m^{-1}-1){\bf1}_{p<m}
                                       -{\bf1}_{m\le p}\big)
$$
since the removed term is independent of $m$. Do the same on the other three matrices by transposition and reflection. We have $g_p\le5/4$ and $|g_m^{-1}-1|\le \min(1,2/m+2/j)$. Thus the new absolute row and column sums are at most $(5/4)\sqrt K(M+4H_L)$. All four together cost at most $5L\sqrt K(M+4H_L)\le7 ML\sqrt K H_L$ since $M\ge18$.

At $s=1$ the part $D_{pm}/q$ of $E_{pm}$ costs at most $4 ML\sqrt K H_L$ by (8). Combine the remaining term $-Lmk/D_{pm}$ with (5). For the factor $b_p$ alone the result is
$$
 \frac{L b_p}{4D_{pm}}\big((L-2)^2-2mk{\bf1}_{p<m}\big).
$$
On symmetric coefficients its quadratic form equals that of
$$
 \frac{L b_p}{4D_{pm}}\big(L(p-4)+4+2mk{\bf1}_{m\le p}\big),       \tag{9}
$$
since the difference is antisymmetric in the column under $m\mapsto L-m$. The other three factors give the transpose and the two reflections. For the first term in (9) use $|L(p-4)+4|\le Lp$, $b_p p\le M\sqrt K$ and $(\rho_m/\rho_p)/D_{pm}=1/(m j)$. Each of the four weighted row sums is at most $LM\sqrt K H_L/2$ since $\sum 1/(m j)\le2H_L/L$. For the second term $m\le p\le M$, the weighted factor $mk/(m j)=k/j$ is at most one, and for its transpose the ratio is $p/m\le1$ on $p\le m\le M$. Each weighted row sum is thus at most $LM\sqrt K/2$.

These bounds, with $M\le9K/8$, prove (3). The largest coefficient of $H_L$ at $s\ge2$ is $12\cdot9/8$, and at $s=1$ it is at most $4+8\cdot9/8$.

## Summing over all pairs

Put $D=w+2h=\sum m_i$ and $K=25h^2$. Applying (3) on each pair and using $\sum_{i<j}(m_i+m_j)^2\le2(h-1)\sum_i m_i^2$, the Hermitian part is bounded below by
$$
 \begin{aligned}
    &(B-2(h-1))D^2/h -h B M^2
                    -(48+14 H_D)K^{3/2}(h-1)D\\
    &\hspace{10mm}\ge
          \frac43D^2-4000 h^6-125(62+14\log D)h^4 D .
 \end{aligned}
$$
The subtracted $h B M^2$ covers every slot below the one-letter cutoff. At $D\ge30\,000 h^4(1+\log h)$ one has $D>150h^3$ and $D>125(62+14\log D)h^4$. For the second inequality check the endpoint using $\log(30\,000 h^4(1+\log h))\le11+5\log h$ and then use monotonicity of $D/(62+14\log D)$. Thus the lower bound is strictly positive. This proves (1). The [translation filtration](planar-ceiling.md#vanishing) applies since the new threshold minus $2h$ is increasing. Substitution of the [pencil degrees](eight-pencil.md#the-normal-projection-at-arbitrary-weight) gives (2).

Run the [rational checks](polynomial-plane.py) for the weighted exterior operators, coefficient bounds, product formula and reflection cancellation and compare standard output with [the transcript](polynomial-plane.log).
