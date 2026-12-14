# Sixth length by a convergent real series

The transport and definite example in the
[six-length reduction](../../explore/five-d-cs-costello/order-six/cartan/six_lengths.md)
pass the following checks.

For the term $J(B)$ of that proof, substitute $A=Bv$ before
differentiating. Then
$$
 J(B)=\int_{A_0/B}^\infty
 \frac{\operatorname{arsinh}(Bv/\sqrt{B^2v+BC(v+1)})}
 {v\sqrt{1+v}}\,dv .
$$
The lower limit gives the positive term
$f_1(A_0,B)/\sqrt{B(A_0+B)}$. Differentiating the numerator
and returning to $A$ leaves
$$
 \frac C{2\sqrt B}\int_{A_0}^\infty
 \frac{dA}{((B+C)A+BC)\sqrt{A+C}} .
$$
Putting $u=\sqrt{(B+C)(A+C)}$ gives exactly the logarithm
in equation (4). The first coefficient in (3) has poles only
at zero and $-B$, which makes $s(B)$ Laurent and allows its
remaining integration by parts. In checking primitive endpoints,
the constant from the second angle must be kept because the
angle has odd powers of $1/\sqrt{A+B}$ at infinity. The analogous
odd powers from the third angle come only from
$\arctan\sqrt{BC/(A(B+C))}$.

For the definite example fix $V=A_0=C=1$, $B_0=5/4$. In the
[five-length result](../../explore/five-d-cs-costello/order-six/cartan/five_control.md)
integrate in $B$ by using $w=1/\sqrt{1+B}$, $0<w<z=2/3$.
After removing $4\pi/3$ the integral becomes
$$
 \int_0^z\left[
 \frac{w^2}{(1-w^2)^3}\log\frac{2-w^2}{w^2}
 -\frac{2w^2}{(1-w^2)^2}\right]dw.
$$
For $k\ge0$ put
$$
 a_k=\binom{k+2}2,\qquad
 b_k=\sum_{j=1}^k\frac{a_{k-j}}{j2^j}.
$$
Expand both denominators and $\log(1-w^2/2)$ on this interval.
All series converge uniformly and the isolated $w^2\log w$
is integrable. The resulting sum is
$$
 \sum_{k\ge0}\frac{z^{2k+3}}{2k+3}
 \left[a_k\left(\log\frac92+\frac2{2k+3}\right)-b_k-2(k+1)\right].
$$
Since $0\le b_k\le a_k\log2$, the bracket has magnitude below
$6a_k$. For $k\ge15$ the successive majorants have ratio
at most $(4/9)(k+3)/(k+1)\le1/2$. Hence the absolute error
after the first $N=300$ terms is bounded by
$12a_N z^{2N+3}/(2N+3)<10^{-100}$ before the common factor.

The [replay](2026-12-13-six-lengths.py) compares this bound with
the dilogarithmic primitive using 420-bit balls. For $v>1$
it uses
$\operatorname{Li}_2(-v)=-\operatorname{Li}_2(-1/v)
 -\pi^2/6-(\log v)^2/2$, obtained by differentiation and
specialization at one. The [receipt](2026-12-13-six-lengths.json)
records the common unique floor after restoring $4\pi/3$ and
multiplying by $10^{90}$.

~~~sh
python3 -B notes/reviews/2026-12-13-six-lengths.py | cmp - notes/reviews/2026-12-13-six-lengths.json
~~~
