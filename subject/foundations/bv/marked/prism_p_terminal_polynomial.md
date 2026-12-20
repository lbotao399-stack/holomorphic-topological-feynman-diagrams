# Full normal-angular prism kernel for the independent affine master p

Keep the same prism orientation, root 5 and physical mark 25 as in the [full q kernel](prism_terminal_polynomial_and_even_ears.md). For p take the raw test \(z_0^3z_1\), with its pairing divided by \(3!=6\), as corresponds to \([\lambda_0^3\lambda_1]\). Denote its normalized conditional terminal polynomial by \(P_p(t)\), \(t=(u_2-u_5)/r_{25}\). Then
\[
\begin{split}
P_p(t)={}&-\frac{9833}{151200}+\frac{2527}{720}t^2-\frac{479}{96}t^4-\frac{2843}{5400}t^6\\
&+\pi^2\left(\frac7{512}-\frac{35}{96}t^2+\frac{785}{1536}t^4+\frac{599}{11520}t^6\right).
\end{split}
\]
The weight \(t^{2a}\) gives \(\int_{-1}^1 t^{2a}P_p(t)dt/2\). The bare value is \(p=2/63+\pi^2/560\), independently agreeing with the earlier conformal Ward relation. Unlike the q kernel, \(P_p(t)\) is positive on the whole physical range \(t\in[-1,1]\). With \(x=t^2\), the cubic coefficient is negative, its second derivative at \(x=1\) is positive, its first derivative there negative, and the value there positive; the rational replay verifies each using a Machin bound on \(\pi\). This implies strictly decreasing in \(x\in[0,1]\) and positive throughout. It does not imply angular positivity for arbitrary prism probes.

## Exact moments and independent normalization check

The \(a=0,1,2,3\) order channels are (rational, coefficient of \(\pi^2\)):
- \((2/63,1/560)\);
- \((-553/6075,473/45360)\);
- \((-29594/259875,289/23760)\);
- \((-1609313/14189175,3677/308880)\).

The same proved balanced degree bound \(\le6\) as q gives the polynomial by rational moment inversion. The redundant \(a=4\) exact solver result, from 102,733 orbits, is \((-3255598/30405375,17227/1544400)\), matching the polynomial exactly. Its reduced 507,656-monomial digest is c48cd09247e9e027db81a7acaae6a3e201b02a52cf34f47c1a417d94196fa899. Signed terminal values at \(t=0,1/2,1\) are \(0.0699029288881,0.0509557097339,0.0224883278832\).

The recurrence over three normal Wick bases is identical to the q proof. For the two holomorphic source rows use \(z_0=z_{02}+z_{25}\) and \(z_1=z_{12}+z_{25}\) (virtual incidence load vectors), of which the first is repeated three times. Its \(3!\) multiplicity in holomorphic Wick is canceled exactly by the affine pairing division \(3!\). The overall prefactor on the dual solver then is \(-1/[2(2a+1)]\) with the same canonical mark sign. The cold fixed-conductance check did not use forest polynomials: evaluate the literal marked determinant at \(\bar z=C(\lambda e_0+e_1)\), extract the cubic coefficient in \(\lambda\) by four symmetric samples, and integrate the real displacement against tensor Gauss–Hermite. This agrees for \(a=0,\dots,4\) at three rational conductance points to better than \(7\times10^{-16}\) and directly verifies the real sign/normal multipliers. It is not numerical identification of scalar period constants. No uncontrolled direct position-space approximation is used.

The three reduced bases contain 907, 4838, 2265 monomials. Reduced orbit data through \(a=3\): \(907/202,\ 8850/1555,\ 45232/8151,\ 169544/32430\). Reduced digests:
- 99fa2e60f880c39c540b5e5ca560e4544ff09c1b6adbb7fe9599e5641102ce2a;
- 961779d871f429f34b44a9d10187ade6267bd9384ba5b179fe737f4a7aaa0874;
- eba491d6341fdbaff79730d839e386cb6671bb469be0fed484afe9f6a1131204;
- 126feb8b228911b624c5a7d551f56d8a8d0ffb170861b4ebf5f362063c5ba813.

The [full fixed-probe exact replay](prism_p_terminal_exact.py) uses Python/NumPy, an in-memory exact integer C accelerator, and the same pinned public solver as q. The [rational positivity replay](prism_p_terminal_rational.py) independently verifies moment inversion and positivity, and the [Gaussian replay](prism_p_terminal_gaussian.py) reproduces the literal fixed-conductance test.

Attaching \(k=2a\) ears at mark endpoints, with an extra relative \(z\) factor for each, gives full normalized raw probe amplitude \(6(-1)^a p[t^{2a}]\), and the odd-\(k\) probe vanishes. In particular at six loops this is \(-6p[t^2]=3318/6075-(473/7560)\pi^2\). Positivity of the conditional polynomial establishes nonzero and alternating full signs throughout this family, opposite to q's \(a\ge1\) sign pattern. This is an ear-decorated family, not a solution of the 50 selected squarefree masters.

The family has the closed formula
\[
 p_a=-\frac{78298a^3+282987a^2+60920a-15750}{4725D(a)}
      +\pi^2\frac{1222a^3+4479a^2+1259a+135}{720D(a)},\qquad
 D(a)=(2a+1)(2a+3)(2a+5)(2a+7).
\]
Its \(\pi^2\) coefficient is strictly positive for every integer \(a\ge0\), proving transcendence of each normalized even moment and its ear-family value, by the ordinary transcendence of \(\pi\). This is not new odd-zeta arithmetic. [Exact closed moment and channel determinant replay](prism_ear_family_closed_moment_replay.py).

Combining the q and p channel vectors gives a further exact arithmetic statement: their determinant is
\[
 -\frac{2445232 a^6+28957024 a^5+136295856 a^4+335839868 a^3+
       462427145 a^2+332282175 a+87058125}{1701000\,D(a)^2}.
\]
Thus at every even number of ears, the two concrete decorated probes span \(\mathbb Q+\mathbb Q\pi^2\) over \(\mathbb Q\); rational linear combinations can isolate either channel. The raw probe normalization factors \(2(-1)^a\) and \(6(-1)^a\) are rational and nonzero and do not change the span. This does not bound the span of other graphs.
