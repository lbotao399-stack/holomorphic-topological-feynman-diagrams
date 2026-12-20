# The two M2 orders give independent cubic amplitudes

Use the [fusion calculation](fusion.md) on three sheets with $M\ge4$ coprime to three. The two incoming line modules carry the highest root $\theta=\alpha_1+\alpha_2=e_1-e_3=\rho$. Their endpoint charge is $p\theta$, where
$$
 p=-c',\qquad \kappa=p(d+p),\qquad
 t=\frac{p^2}{\kappa}=\frac{3}{M+3},\qquad
 h=h_\theta=3t-2 .
$$
Take the stress tensor $T$ and the cubic primary $W$ of [the ordered three-sheet product](spin3.md), with modes $L_j,W_j$ multiplying $z^{-j-2},z^{-j-3}$ respectively. Write the outgoing weight as $\nu=r_1\alpha_1+r_2\alpha_2$ and the cubic eigenvalue as $w_\nu$. The following are the full multiplicities in the **simple** screened line algebra.

| $(r_1,r_2)$ | Copies | $h_\nu-2h$ | $w_\nu$ | Period used |
|---|---:|---:|---:|---|
| $(0,0)$ | 1 | $4-6t$ | $0$ | reflected two-point pairing |
| $(1,1)$ | 2 | $2-3t$ | $0$ | both orders of $\alpha_1,\alpha_2$ |
| $(1,2)$ | 1 | $1$ | $-p(p-d)(2p-d)$ | one $\alpha_1$ |
| $(2,1)$ | 1 | $1$ | $p(p-d)(2p-d)$ | one $\alpha_2$ |
| $(2,2)$ | 1 | $2t$ | $0$ | no screening |

The multiplicities follow by the [two unit steps](fusion.md#a-segment-on-every-adjacent-pair) on the list $(1,0,-1)$. The cubic column is obtained by substituting the three charges $p(r_1,r_2-r_1,-r_2)$ divided by $z$ in $W(z)$. The two ordered integrals in the middle channel have identical ground amplitude. They are distinguished by the first cubic descendant and interchanged by a counterclockwise half turn with coefficient $\exp(\pi\mathrm i(2-3t))$.

## Charged null relations

Write $v_\theta$ for the incoming top state. With the centre projected out, a positive current mode $J_{i,n}$ acts on a negative mode $J_{j,-n}$ by $n\kappa(\delta_{ij}-1/3)$ in the commutator, using the sheet metric. Write $J_{1,-1},J_{2,-1}$ as independent creators. Here $h$ is the conformal weight of each incoming top. The [mode calculation](channels.py) gives
$$
 \begin{aligned}
 W_0 v_\theta&=0,\qquad
 W_{-1}v_\theta=\frac{\kappa(1-3t)}2 J_{2,-1}v_\theta,\\
 (h+1)W_{-2}v_\theta&=2L_{-1}W_{-1}v_\theta,\\
 W_{-1}^2 v_\theta&=\kappa^3(1-3t)
 \left(\frac{2-3t}{3}L_{-2}+\frac{t-1}{4t}L_{-1}^2\right)v_\theta .
 \end{aligned}
$$
For example the cubic and derivative terms of $W_{-1}$ give $-p^2+dp/2$ on the second creator. The replay expands each ordered Wick monomial in current modes with the mode numbers summing to the specified index. At these energy levels $|n|\le2$ suffices. The two identities vanish in the Fock image of the Verma module, so they also vanish in its simple quotient since the map is nonzero on the top line. The condition $h+1=0$ would require $M=6$.

## How many data determine a three-point amplitude?

Consider trilinear Ward functionals on three Verma modules, using the contragredient of the outgoing simple top to label the third module. Impose the two displayed relations and their descendants at the moving incoming field alone. Place the fields at $0,1,\infty$. Write $F$ for the amplitude of the three top states, $G$ for the same test with $W_{-1}$ on the field at $1$, and $Z$ for the transmitted $W_1$ acting on the output before projection to the top.

**At most $F,G$ are needed.** For the reduction one can send all three points to finite positions by a Möbius map. Order words first by their number of $W$ modes and then by their number of $L$ modes. Commuting two $W$ modes costs two cubic letters by [the cubic product](spin3.md#wick-contractions). Commuting $L$ through a mode costs one Virasoro letter in the commutator. Thus at the leading count the negative modes commute and nonnegative ones acting on lower descendants reduce to lower counts.

For spin $s=2,3$ use a meromorphic test of order $s-1-j$ at a point to remove a mode of index $-j$ with $j\ge s$. Take just that power of the coordinate difference, so the test is regular at the other two points and regular as a $(1-s)$-differential at infinity. This leaves only $L_{-1}$ and $W_{-2},W_{-1}$. Global tests of degrees at most two evaluate freely at the three points and eliminate the three $L_{-1}$. Global tests of degrees at most four have five independent values and first derivatives when the derivative at the moving point is omitted. A polynomial in the kernel would have at least five zeros with multiplicity. Thus only the powers of $W_{-1}$ on the moving field remain. At exponent at least two the second quadratic-level relation lowers the cubic count. These reductions terminate on every word.

For the return to $0,1,\infty$, let $B$ denote insertion of $W_{-2}$ on the moving field. Inserting $W(z)$ gives
$$
 \frac G{(z-1)^2}+\frac B{z-1}+\frac{G_0}{z^2}+\frac{B_0}{z},
$$
where the last two coefficients are the corresponding insertions at zero. The $z^{-3},z^{-4}$ coefficients at infinity give
$$
 2G+B=w_\nu F,\qquad 3G+B=Z .
$$
In particular $Z=G+w_\nu F$. By translation and the first quadratic-level relation,
$$
 (h+1)B=2(h_\nu-2h-1)G,\qquad
 2(h_\nu-h)G=(h+1)w_\nu F .
$$
Only $(1,1)$ has $h_\nu=h$. Hence the bounds on the spaces of functionals are precisely the multiplicities in the table. The simple-module intertwiners pull back injectively to these functionals. Indeed their matrix elements on descendants obey the generator Ward identities, and dilation recovers the dependence on the separation from the value at one. Their dimensions already attain the bounds by [fusion](fusion.md#identification-and-the-sheet-polynomial). Consequently **every** Ward functional constructed with these relations descends to the simple modules. This dimension argument avoids a conjecture about the whole Fock space.

## The integrals

Use the ordered branches for which all real distances are positive, extracting the common charge factors and the corresponding continuation phases. Put the incoming ground fields at $0,1$. An insertion of charge $-p\alpha_i$ at $u$ contributes $[u(1-u)]^{-t}$ since $\langle\theta,\alpha_i\rangle=1$. With $0<u<v<1$, one of each kind contributes
$$
 f(u,v)=[u(1-u)v(1-v)(v-u)]^{-t}.
$$
Use the same order of integration variables in both chambers, exchanging the root labels. The ground integral is the same for the two orders.

For completeness the integrations for descendants use compact chains with transported branches. For one insertion regularize the endpoints as in [the compact-period construction](PERIOD.md#compact-cycle-on-the-domain-of-the-bare-integrand). For two, separate the corners $(0,0),(1,1)$ of the closed triangle by the ratios $u/v,(1-v)/(1-u)$ respectively. The resulting five faces have powers modulo integers $-t$ on the original faces and $-3t$ on the two new faces. All are nonintegral in this range. Truncate each face at small distance $\varepsilon$ and add its outward boundary correction, a positively oriented loop in the local normal coordinate with coefficient $1/(\exp(2\pi\mathrm i\,s)-1)$ for power $s$, with the product corrections at double faces. In each collar the loaded interval has just its far boundary. At corners the product boundary signs cancel. This gives a closed integration chain away from every collision, with the convergent moments obtained by shrinking the collars. Integer shifts of the powers preserve the same branch system.

These integrals obey the Ward identities. For a current $A=T,W$ and a screening field $V$, let $B_j$ be the coefficient of $(z-u)^{-j}$ in $A(z)V(u)$. A test $g$ at the screening gives the sum of $g^{(j-1)}B_j/(j-1)!$. Integrating by parts gives $g$ times the sum of $(-1)^{j-1}\partial^{j-1}B_j/(j-1)!$, the negative of the residue of $V$ on $A$ by reversed expansion. This is zero by [screening](screening.md). All remaining residues are the three module actions. The charged nulls hold at the moving insertion before integration. For more singular descendants the integral is defined on the compact chain, with no shrinking assumed.

Let $S_2$ denote [Selberg's integral (1.1)](https://arxiv.org/abs/0710.3981v1) on the unit square. The two required moments are
$$
 \begin{aligned}
 I_j&=\int_{0<u<v<1} (v-u)^j f(u,v)\,du\,dv
     =\frac12 S_2(1-t,1-t,(j-t)/2),\qquad j=0,1,\\
 S_2(A,A,C)
 &=\frac{\Gamma(A)^2\Gamma(A+C)^2\Gamma(1+2C)}
         {\Gamma(2A+C)\Gamma(2A+2C)\Gamma(1+C)} .
 \end{aligned}
$$
Both are strictly positive. To compute $Z$ for $\alpha_1$ at $u$ and $\alpha_2$ at $v$, the first creation term is
$$
 \frac p\kappa
 \left[(1-u)(J_{1,-1}-J_{2,-1})
       +(1-v)(J_{1,-1}+2J_{2,-1})\right]v_\theta .
$$
On a level-one state, the part of $W_1$ reaching the top is
$$
 \left(-p^2+\tfrac72dp-3d^2\right)J_{2,1}
 =-(p-2d)(p-3d/2)J_{2,1}.
$$
The two columns therefore give the amplitude matrix
$$
 \begin{pmatrix}F_{12}&F_{21}\\ Z_{12}&Z_{21}\end{pmatrix}
 =\begin{pmatrix}
 I_0&I_0\\
 p(p-2d)(p-3d/2) I_1&-p(p-2d)(p-3d/2) I_1
 \end{pmatrix}.
$$
Its determinant is nonzero since $p/d=3/M$. Independently, at the moving field $W_{-1}$ inserts $\kappa(1-3t)c'/2$ times the continued moment with factor $(v-u)^{-1}$. For this last statement integrate the logarithmic derivatives in $u,v$ first for $\operatorname{Re}t<0$. They equate the moment of $1/(1-v)-1/(1-u)$ to that of $1/(v-u)$ by reflection. The gamma recurrence gives $I_1/I_{-1}=-t(1-3t)/[(3-5t)(2-3t)]$, so $G_{12}=Z_{12}$ as required.

For either single screening the top integral is $\Gamma(1-t)^2/\Gamma(2-2t)$. Without screenings it is one on the branch after extracting the separation power. For the vacuum pairing take the charge $(2d-p)\theta$ at zero instead of $p\theta$. Its top has the same $h,W_0$ and the output $2d\theta$ has both eigenvalues zero. The Wick exponent $2p(2d-p)/\kappa=-2h$ gives a nonzero pairing. This uses the reflected Fock realization of the second input and keeps the two charged nulls at the moving field. It avoids any assumption of convergence for a four-screening chamber.

## Exchange

Write $\mathcal Y$ for a chiral intertwiner. Use the positive half turn given on identical ground states by
$$
 \mathcal Y(v_\theta,z)v_\theta
 \longmapsto e^{zL_{-1}}\mathcal Y(v_\theta,e^{\pi\mathrm i}z)v_\theta .
$$
In the two-copy channel the leading term picks up $\exp(-\pi\mathrm i h)$. The level-one term has an extra minus sign. The translation correction has zero transmitted $W_1$ component because $[W_1,L_{-1}]v_\theta=3W_0v_\theta=0$. Since $F,Z$ determine the full intertwiner, in the displayed ordered basis the exchange is
$$
 \exp\!\big(\pi\mathrm i(2-3t)\big)
 \begin{pmatrix}0&1\\1&0\end{pmatrix}.
$$
Every other channel has nonzero $F$, so the exchange is $\exp(\pi\mathrm i(h_\nu-2h))$. At $M=4$ the two opposite cubic eigenvalues both have exchange $-1$. The eigenvalues on the two copies of $\theta$ are $\exp(5\pi\mathrm i/7)$ and $-\exp(5\pi\mathrm i/7)$.

Run `python3 -IB channels.py | cmp - channels.log` for the [symbolic checks](channels.log). Independent derivation of the ordered moments and the Ward dimension test by Codex `bulk_four`.
