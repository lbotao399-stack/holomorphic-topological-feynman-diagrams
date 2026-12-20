# A57. Component test on arbitrary sources

Hold the printed antibracket, $\Omega$, $c$, $\gamma$ and all component variables fixed as in the [review](README.md). Pair a field-independent even inhomogeneous form with $b$ on its left, or an odd form with $\beta$ on its right, in the order of the kinetic density. Here even and odd refer to total parity. Take its coefficient at one of $1,\bar\theta^{\dot+},\bar\theta^{\dot-},\bar\theta^{\dot+}\bar\theta^{\dot-}$ to be a free graded test variable.

For the even source $J$ and odd source $J'$ the component calculation gives

$$
\begin{aligned}
\left(\int\Omega\wedge[b J]_{(0,2)},c\right)^{(j)}
&=(-1)^{j+1}J^{(j)},\\
\left(\int\Omega\wedge[J'\beta]_{(0,2)},\gamma\right)^{(j)}
&=(-1)^{j+1}J'^{(j)},\qquad j=0,1,2 .
\end{aligned}
$$

In degrees zero and two the coefficient comes from $\Omega\wedge\bar\theta_{\dot a}\bar\theta^{\dot a}=-d^4x_E$. In degree one the odd test or odd exterior coordinate crosses the left derivative. The [control](diagnostic.py) varies the sign of each of the three form degrees of the dual field independently. Among the eight choices on each dual only $(-1,+1,-1)$ yields unit pairing on all four monomials. With this test change all four kinetic images agree and all four squares vanish. This diagnoses the relative sign. No field change is applied to the source or to the other benchmarks.

Run `python3 -B diagnostic.py | cmp - diagnostic.log`. [Log](diagnostic.log).
