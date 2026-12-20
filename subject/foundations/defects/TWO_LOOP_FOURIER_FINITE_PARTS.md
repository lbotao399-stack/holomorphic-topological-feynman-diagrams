# Exact small-momentum finite parts for the two-loop scalar kernels

Let \(k_N(x)=k_1(x)\) and \(k_D(x)=k_D(1;x)\) be the unit-height scalar kernels in the [Neumann](NEUMANN_TWO_LOOP_FOURIER_WARD.md) and [Dirichlet](DIRICHLET_TWO_LOOP_FOURIER_WARD.md) Ward notes. The even/odd Fourier transforms have logarithms whose next coefficients are also exact:
\[
F_D=\lim_{R\to\infty}\left[\int_0^R k_D(x)\,dx+\frac{32}{15}\log R\right]
=-\frac{272}{225}+\frac{32}{15}\log2 ,
\]
\[
F_N=\lim_{R\to\infty}\left[\int_0^R xk_N(x)\,dx+\frac{64}{105}\log R\right]
=\frac{2672}{11025}+\frac{64}{105}\log2 .
\]
For \(v=|pA|\), with \(\gamma\) the Euler constant and the same normalized chain orientation, this gives
\[
\mathcal K^{\mathrm{Dir}}
=i\lambda_1\lambda_3\,\operatorname{sgn}(p)
\left[\frac{16\pi}{15}v\log(1/v)-
\pi\left(\frac{16\gamma}{15}+\frac{F_D}{2}\right)v+o(v)\right],
\]
\[
\mathcal K^{\mathrm{Neu}}
=\lambda_1\lambda_3
\left[-\frac{32\pi}{105}v^2\log(1/v)+
\frac{\pi}{2}\left(F_N-\frac{64}{105}(1-\gamma)\right)v^2+o(v^2)\right].
\]

## Exact scalar integrations

Use \(x=t^2\) in the elementary radial expressions, then convert the part \(t>1\) by \(t\mapsto1/t\). On \(0<t<1\) the inverse trigonometric terms become \(2\arctan t\) and \(2\operatorname{artanh}t\). Put
\[
A(t)=\tfrac12(t^{-2}+1-t^2-t^4),\quad
B(t)=\tfrac12(t^{-2}-1-t^2+t^4).
\]
Each finite part becomes \(\int_0^1 [G+C\arctan t+D\operatorname{artanh}t]dt\), with the entire bracket taken together at zero, where the divergent powers cancel. The coefficients are
\[
\begin{array}{c|lll}
&G&C&D\\
\mathrm{Dir}
&4t/3-2t^{-5}+34/(15t)
&-2[A(t)+t^{-2}A(1/t)]
&2[B(t)+t^{-2}B(1/t)]\\
\mathrm{Neu}
&2(t^5+t)-(4/3)t^{-5}+128/(105t)
&-2[t^2A(t)+t^{-4}A(1/t)]
&-2[t^2B(t)+t^{-4}B(1/t)] .
\end{array}
\]
The terms \(64/(15t)\) (included in \(34/(15t)\)) and \(128/(105t)\) implement the respective finite-part subtraction after the reciprocal substitution. For Laurent polynomial primitives \(P'=C\), \(Q'=D\) choose \(Q(1)=0\) and the Laurent primitive P with no constant term. Integration by parts leaves \(G-P/(1+t^2)-Q/(1-t^2)\), respectively
\[
\frac{16t}{15}+\frac{64t}{15(1+t^2)}-\frac{8}{5t^5},
\qquad
\frac{12t^5}{7}+\frac{292t}{105}+\frac{128t}{105(1+t^2)}-\frac{128}{105t^5}.
\]
Add back \(P\arctan t+Q\operatorname{artanh}t\) to the primitive of this rational remainder before taking endpoints. The paired endpoint values (at 1,0) are \((14/15+(32/15)\log2,\ 482/225)\) and \((208/105+(64/105)\log2,\ 19168/11025)\). This yields the finite parts.

To pass from finite parts to the small-momentum coefficients, subtract the leading tails \(-32/(15x)\) or \(-64/(105x^2)\) for \(x\ge1\). The remainder in the Dirichlet cosine integral is integrable, and that in the Neumann sine integral divided by v is dominated by its first absolute moment. Use \(\int_1^\infty\cos(vx)dx/x=-\mathrm{Ci}(v)\) and \(\int_1^\infty\sin(vx)dx/x^2=\sin v-v\mathrm{Ci}(v)\), with \(\mathrm{Ci}(v)=\gamma+\log v+o(1)\). The formulas above follow using the exact Ward Fourier normalizations and parity.

The replay checks the two rational reductions and endpoint limits symbolically, and independently approximates the finite parts from the original elementary scalar kernels with successively larger integration windows. These constants do not involve a contact prescription or number-theoretic hypothesis.
