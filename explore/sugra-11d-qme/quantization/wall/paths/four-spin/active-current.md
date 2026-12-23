# Four quadratic fields with four closed currents

Use the [separated fourfold restriction](lattice-high.md#four-fields), with $K_j$ the kernel of the alternating quadratic bracket sum as in the [passive test](passive.md#the-quadratic-calculation). At determinant nine write $D,C_4$ for the two- and four-form currents and $(s,r,q)$ for their counts and the remaining open degree. For
$$
               (s,r,q)=(4,0,6),\ (3,1,4),\ (2,2,2)
$$
the fourfold restriction is an alternating quadratic action on a threefold restriction whenever its outgoing action vanishes on $K_5$. This includes all Taylor orders in every current. It applies to every open summand in the cited list.

## One active current

Polarize the current slots. For $(4,0,6)$ choose an active two-form, represented by momentum $p$ and potential $\varepsilon$ modulo $p$. Its symbol $p\wedge\varepsilon$ at Taylor order $m-1$ has momentum degree $m$. In the other cases choose one active four-form and remove its volume by writing it as $\iota_Y\Omega$ for a divergence-free vector $Y$. Its symbol at Taylor order $m$ has momentum degree $m$ and polarization $u$ satisfying $p(u)=0$. For either active slot let $A_j$ denote the alternating action on this slot alone from restrictions on $K_j$ to restrictions on $K_{j+1}$. It lowers the momentum degree by one. The identity $A_{j+1}A_j=0$ follows from the Lie bracket on the active slot and the kernel condition.

Freeze all other slots at fixed degrees. If their polynomial type is $\mu$, write
$$
                  \lambda=(N-\mu_5,\ldots,N-\mu_1)
$$
with $N=9$ on the two-form test and $N=8$ on the four-form test. This is the type on the active slot together with the four quadratic arguments, in the covariant momentum convention. The other three currents allow three horizontal strips. Before these strips, in the two-form test, there are two open words of combined length six, hence at most four boxes in the first two rows. The three potential covectors add three. Thus $\mu_4+\mu_5\le7$, $\mu_4\le5$. In the four-form test the frozen tensor before the strips has size seven and width at most five, giving the same inequalities. Consequently
$$
\begin{array}{c|c|c|c|c}
\text{active}&\lambda_1\le&\lambda_2\ge&\lambda_1+\lambda_2\ge&m\ge\\\hline
 D&9&4&11&2\\
 C_4&8&3&9&1
\end{array}
$$
The bounds on $m$ follow since the four quadratics supply at most eight lower labels and the active slot adds $m+1$ or $m$ respectively.

## Polynomial ranks

We verify $\ker A_4=\operatorname{im} A_3$ in exactly this range. Use the [one-vector highest chart](fifth.md#four-quadratic-fields), ordering directions $5,1,2,3,4$. Write $-\lambda=(-d,v)$ in increasing argument weights, with four horizontal entries $v$. The active momentum degree on $K_j$ is $l=m+4-j$, where
$$
              m=d-5-\sum_{i=1}^4 v_i \quad(D),\qquad
              m=d-3-\sum_{i=1}^4 v_i \quad(C_4)
$$
with the sums over horizontal directions. The [branching calculation](active-current.py) enumerates every horizontal type on $\Lambda^4 L_2$ tensored with the horizontal covector or vector polarization. Let $k_j$ be the multiplicity of $v$ after restricting to $K_j$. Let $h_j$ be the true polynomial multiplicity at $(-d,v)$ on $K_j$ tensored with the active jet. For $V$ the vector representation the jet characters in argument weights are
$$
\begin{aligned}
 D &: [V^*\otimes\operatorname{Sym}^lV^*]-[\operatorname{Sym}^{l+1}V^*],\\
 C_4 &: [V\otimes\operatorname{Sym}^lV^*]-[\operatorname{Sym}^{l-1}V^*].
\end{aligned}
$$
These give $h_j$ by Pieri.

At $p=e^5$ evaluate the highest array on horizontal polarizations. This embeds the polynomial multiplicity into the $k_j$ horizontal coordinates. Indeed at $p=(x_1,\ldots,x_4,t)$ with $t\ne0$ use
$$
               g=1+\sum_{i=1}^4(x_i/t)E_{5i},
$$
where $E_{5i}$ sends the horizontal vector $e_i$ to $e_5$. Act by $g$ on the distinguished fields and multiply by $t^l$. For a vector the transformed polarization reduces to $u_{\rm hor}$ by incidence. For a potential it reduces to $\varepsilon_{\rm hor}-\varepsilon_5 x/t$ by the gradient relation. This formula gives the [frame operator](../coupled-nine/five.hpp) by differentiation, including the potential correction. It can be used on all horizontal coordinates, allowing rational continuation.

For each $j=3,4$ impose the opposite shear $E_{15}^{d+v_1+1}$ before the action rows. It fixes momentum $e^5$ infinitesimally and has zero action on both horizontal polarizations there, modulo the gradient in the covector case. Thus it acts only on the $K_j$ labels. On polynomial highest arrays these rows vanish by the $\mathfrak{sl}_2$ string of length $d+v_1$. The [matrix calculation](active-current.cpp) obtains rank $k_j-h_j$ for the shear rows in every tested type. Their kernel is therefore exactly the polynomial multiplicity. The additional rank upon stacking the action rows is a lower bound $r_j$ for the rank on that multiplicity. The computation extends the arrays to the horizontal highest spaces of the full exterior powers, which surject onto the corresponding spaces on $K_j$ by linear complete reducibility. All rows use cycles on the restricted labels.

Use the [certified bracket cycles](fifth.md#four-quadratic-fields) in grades through five, retaining in grade five only weights with two largest lower counts summing to at least four. Omitting tests can only weaken a rank lower bound. The modular first kernel dimensions agree with the characteristic-zero dimensions independently obtained from [passive exactness](passive.md#the-quadratic-calculation). Hence the cycles lift over the respective localizations. The horizontal highest spaces on the full exterior powers have their character dimensions at both primes. The [two-prime record](active-current.log) gives
$$
\begin{array}{c|r|rr|rr|rr}
 &\text{weights}&k_3&k_4&h_3&h_4&r_3&r_4\\\hline
 D&736&947&10725&943&10573&899&9674\\
 C_4&860&1430&14586&1424&14301&1351&12950
\end{array}
$$
At every weight separately $r_3+r_4=h_4$. The complex identity proves exactness.

## Restoring all slots

At the smallest active momentum degree present, the outgoing equation one degree lower uses only the active action. The calculation gives a polynomial primitive at active degree one higher. Choose it equivariantly in the spatial group, retaining all projections on the frozen slots. Subtract the full alternating action. On the other slots this action preserves the higher active degree, so the smallest remaining active degree increases. The total derivative bound terminates the procedure. Symmetrize the primitive on the slots of each current and project to the prescribed open tensors. This proves the assertion.

Run `python3 -IB active-current.py | cmp - active-current.log`.
