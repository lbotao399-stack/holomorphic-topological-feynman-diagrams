# Lifting relative symbols and descending to the marked vector

Use the [two potential momenta](../#relative-symbols) $p_+=k-Q/2$, $p_-=-k-Q/2$, and let $F=p_+\wedge u$, $G=p_-\wedge v$. For relative degree $d\ge2$ put $\sigma=(-1)^d$. Write the leading symbol as $f(k;u,v)=f^{be}(k)u_b v_e$. Its coefficient is transverse in both indices, with $f^{eb}=\sigma f^{be}$. Define
$$
 C_f(k;F,G)=
 -\frac{F_{ab}G_{ce}}{(d+\sigma)(d+1-\sigma)}
       \frac{\partial^2 f^{be}(k)}{\partial k_a\partial k_c}.
 \tag{1}
$$
This is a right inverse of the leading-symbol map. It commutes with the strict vector bracket, which leaves $k$ fixed.

Indeed, write $\partial_z=z\cdot\partial_k$ with the other arguments fixed. Differentiating $k_b f^{be}=0$ twice and using the Euler identity gives
$$
 (k\wedge u)_{ab}(z\wedge v)_{ce}
       \frac{\partial^2 f^{be}}{\partial k_a\partial k_c}
 = d\big(\partial_z f(k;u,v)-\partial_v f(k;u,z)\big)
          +(1-\sigma)\partial_u f(k;z,v).
$$
Setting $z=k$ after the derivatives gives $[d(d+1)-1+\sigma]f(k;u,v)$. The minus sign in (1) compensates the sign of the second momentum. Expanding in the two form momenta now gives the entire lift
$$
 C_f(k;F,G)=f(k;u,v)
   +\frac{\partial_u f(k;Q,v)-\partial_v f(k;u,Q)}{2(d+\sigma)}
   +\tfrac14 C_f(k;Q\wedge u,Q\wedge v).
 \tag{2}
$$
The three terms have relative degrees $d,d-1,d-2$. In particular the middle term for odd $d$ agrees with the [first-drop calculation](../#vector-bracket-and-the-first-drop-in-degree). The denominator of (1) vanishes at $d=1$, where the [marked-vector identification](../marked/) applies instead.

## Full transport at one omitted vector

For the vector in slot $i$ write $x=v_i$, $q=q_i$, so $q(x)=0$. In the following formula $C=C_f$ omits this vector. Use $D=\partial_q$ at fixed two-forms, $A F=q\wedge\iota_x F$ and the sign $\epsilon_i=(-1)^{i+1}$ with slots numbered from zero. Apart from the lifted strict vector bracket, the differential contributes
$$
\begin{aligned}
 \epsilon_i\bigg[&
 \sum_{\substack{3\le j\le d-2\\j\ \mathrm{odd}}}
     \frac{2^{1-j}k(x)}{j!}D^j C(k;F,G)
 -\sum_{\substack{2\le j\le d-2\\j\ \mathrm{even}}}
     \frac{Q(x)}{2^j j!}D^j C(k;F,G)\\
 &+\sum_{\substack{1\le j\le d-2\\\mathrm{Taylor\ orders}}}
     \frac{D^j}{2^j j!}\big(
       C(k;A F,G)+(-1)^j C(k;F,A G)\big)\bigg] .
\end{aligned}                                                    \tag{3}
$$
Sum over all omitted slots. Here $Q(x)$ is unchanged by omitting $q$. To verify (3), transport of the first form gives
$$
 (p_++q)\wedge\iota_x F=p_+(x)F+A F
$$
and shifts $k$ to $k+q/2$. The second form uses the negative shift. Expand both polynomials at fixed $F,G$. The terms of orders zero and one in $q$ cancel the nonstrict vector bracket by translation invariance and traceless linear covariance. This cancellation occurs with the two-forms left as tensors, using $Q(x)$ for the common transport. Insert the physical momenta after the cancellation. Formula (2) then subtracts each successive leading coefficient from (3).

For example, at $d=4$ the expression in (3) divided by $\epsilon_i$ is
$$
 \tfrac12 D\big(C(k;A F,G)-C(k;F,A G)\big)
 +\tfrac18 D^2\big(C(k;A F,G)+C(k;F,A G)-Q(x)C(k;F,G)\big).
$$
For any even $d$ write
$$
 H(t)=d\,\partial_q f(k;q,t)+\partial_t f(k;q,q).
$$
It satisfies $H(k)=0$. The first drop is
$$
 \frac{\epsilon_i}{2(d+1)}
 \left[u(x)H(v)-v(x)H(u)
 -\frac{k(x)}d\big(\partial_u H(v)-\partial_v H(u)\big)\right].
 \tag{4}
$$
Indeed only $j=1$ in the last sum contributes. With $F=k\wedge u$, $G=-k\wedge v$, use $A(k\wedge u)=k(x)q\wedge u+u(x)k\wedge q$. In terms of (1),
$$
\begin{aligned}
 D C(k;k\wedge q,k\wedge v)
   &=-\partial_q f(k;q,v)-C(k;k\wedge q,q\wedge v)
     =-H(v)/(d+1),\\
 D C(k;q\wedge u,k\wedge v)-D C(k;k\wedge u,q\wedge v)
   &=\big(\partial_u H(v)-\partial_v H(u)\big)/(d(d+1)).
\end{aligned}
$$
On the second line the two derivatives of the displayed form arguments cancel. In both lines $D$ acts only on the first argument of $C$.

## Relative degrees two and one

At $d=2$ all sums in (3) are empty. Thus the entire complex in relative degrees at most two splits as the strict bracket on $S_{(2,2)}$ and the marked-vector complex. Equivalently, a symmetric product of two undifferentiated forms splits into its algebraic curvature part and its fully alternating four-form. The transport of the product is its Lie derivative. Integrating the common transport by parts leaves at most one derivative on the omitted vector.

For basis vectors $e_i$ put $F_{ij}=F(e_i,e_j)$ and $F_{xj}=F(x,e_j)$, and likewise for the other tensors. For even $d$, the highest-weight symbol $k_1^{d-2}(k\wedge u)_{12}(k\wedge v)_{12}$ has lift $-k_1^{d-2}F_{12}G_{12}$. All form arguments in (3) belong to the span of $e_1,e_2,x$. The successive subtractions by (1) preserve this property. Hence there is no direct four-form component from even $d$ in this splitting, by alternation and the span of the highest-weight orbit.

For $d=3$ the symbol $k_1^2(k\wedge u\wedge v)_{123}$ has lift $-k_1(F_{12}G_{13}-F_{13}G_{12})$. At equal forms the contribution (3) divided by $\epsilon_i$ becomes
$$
 q_1^2(F_{12}F_{x3}-F_{13}F_{x2})
 +q_1 F_{x1}(q_2F_{13}-q_3F_{12}).
$$
Antisymmetrize the four form indices only. The second term vanishes because $e_1$ occurs twice. The first gives the marked component
$$
             -\tfrac23 q_1^2(F\wedge F/2)(e_1,e_2,e_3,x).
$$
This is a chain component for (1). Its value on cohomology depends on the other terms of the descent.

Run `python3 -IB lift.py` with SymPy for the [exact polynomial checks](lift.py).
