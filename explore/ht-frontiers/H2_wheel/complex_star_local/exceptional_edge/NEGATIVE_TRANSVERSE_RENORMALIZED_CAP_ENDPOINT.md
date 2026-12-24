# A nonzero weighted ε-endpoint coefficient after the transverse finite part, for a scaled edge cap

Keep the actual transverse two-surface \(a=i+u,\ T=-\epsilon a(1+iu),\ b=(T-a)/(1+a)\), with orientation \(du\wedge d\epsilon\). Apply the symmetric transverse Hadamard finite part [previously defined at positive fixed \(\epsilon\)](NEGATIVE_TRANSVERSE_FIXED_DETUNING_HADAMARD.md). This note treats a single *specified actual scaled edge cap*, not the complete fibre or a physical contour identification.

Put \(R=(x+z)/\epsilon\), \(B=y/\epsilon\), and take an ordinary smooth cap profile \(\Psi(R,B)\) supported where \(R\le R_0\), \(|B-1|\le b_0\), and equal to one near \((0,1)\), with \(R_0,b_0>0\) sufficiently small. Keep the complete \(t\in[-1,1]\) strip and complete physical \(y\) support of this profile. Its \(v=(B-s_0)/R\) coordinate is therefore not bounded uniformly near the edge. The reflected cap, if desired, is a separate identical contribution. The reference fibre here is the exact signed Euler-normalized compact source with its original principal star powers and its isolated-star finite parts for \(u\ne0\).

## Uniform cap distribution after extracting ε³

The actual cap fibre can be written \(F^{\rm cap}_\epsilon(u)=\epsilon^3 f_\epsilon(u)\), where \(f_\epsilon\) has the prescribed transverse Hadamard extension. For tests supported in a sufficiently small fixed \(u\) interval, the distributions \(f_\epsilon\) converge as \(\epsilon\downarrow0\) to a finite-part distribution \(f_0\). This is a statement about the scaled physical cap. It does not follow from a fixed-\(\epsilon\) remainder with unknown constants, and it is not used outside the cap.

Here is the uniform argument. In coordinates \(R,t,Y=B-s_0\), \(s_0=(1+\epsilon)^{-1}\), use the scaled stars \(\widehat U=U/\epsilon^2\), \(\widehat V=V/\epsilon\). On the physical cap \(\widehat U/R\) is uniformly nonzero and off its principal cut (at \(u=0,R=Y=0\) it is \(-(t+i)/2\)). The exact constant dark displacement at the old edge is \(d(1-iu)\), \(d=u/(1+\epsilon)\). Thus the same resolved procedure as at fixed \(\epsilon\) now acts in \(R\), with \(\widehat V/R\) in its outer region and \(\widehat V/|d|\) in its inner region. At \(u=R=0\) the latter angular data come from the corrected linear dark star \(t/2+i((1+\epsilon)v-1/2)\). In the inner crossing chart \(R=|d|\rho,\ Y=|d|w\), the transverse determinant at the projected face remains bounded below uniformly: the two relevant derivatives tend to \(t/2=\pm1/2\) in \(\rho\) and \(1+\epsilon\) in \(w\).

Factor the actual Euler branch powers, including \((-a(1+iu))^{9/2}\) on its fixed branch. The nominal order-two **source numerator** cancels identically over the local shape parameters: its homogeneous degree-eleven polynomial is zero, as checked by the earlier rational-in-\(a\) replay and homogeneity in \(T\). This cancellation is invoked *before* dividing by the moving star powers. To control the normalized difference, separate a term \(V_\epsilon^q A_\epsilon -V_0^q A_0\) into the smooth coefficient difference times \(V_\epsilon^q\) and the algebraic factor \(V_\epsilon-V_0\) times the usual degree-\((q-1)\) polynomial. In the outer resolved chart the latter difference divided by \(\epsilon\) retains one \(R\)-factor, with angular size at most \(C(1+|v|)\); in the inner resolved chart it retains one \(|d|\)-factor with size at most \(C(1+|w|)\). Indeed the exact scaled dark constant, normal coefficient and physical \((R,Y)\) coefficients are smooth in \(\epsilon,u\), with the constant displacement proportional to \(u\). The bright difference similarly retains its explicit radial factor. Thus dividing the canceled group by one more \(\epsilon\) does not worsen either the pair degree or the relevant tail powers.

On the outer half \(R\ge M|d|\), the \(j\le3\) derivatives of the angular family in the radial Taylor procedure have uniform regular-tail majorants \(C|v|^{j+1/2-d_{\rm b}}\), \(d_{\rm b}=i+k+p\ge5\). On the inner half, the \(j\le2\) derivatives after the \(|d|^{-2}\) leading scale have the uniform majorant \(C\rho^{d_{\rm b}-9/2}|w|^{j+1/2-d_{\rm b}}\) in its large-\(|w|\) part, and the same integrable radial margin \(\rho^{1/2}\) or better near \(\rho=0\). These are the same power-counting bounds as the fixed-\(\epsilon\) resolved proof, but here the stars were divided by their \(\epsilon\) scales first and the lower bounds and shape derivatives are uniform up to \(\epsilon=0\). At bounded \((t,v)\) and bounded inner \((\rho,w)\), smooth principal finite-part pullbacks and the transverse angular face integration give continuity with uniform finite seminorms. Smooth cap-profile derivatives retain these tail estimates; the profile is constant near the joint edge. Thus the exact moments for both power subtraction coefficients and the logarithmic/remainder pairings converge by dominated convergence in their resolved charts. After applying the same symmetric Hadamard formula to \(u\) one gets \(f_\epsilon\to f_0\) on compactly supported tests, without exchanging an unrenormalized \(u\)-integral with the limit.

## A concrete nonzero test coefficient

The limiting distribution in this cap has \(C/u^2\) as its leading even singularity, since the cap equals one in the small joint region and its whole-angular matched crossing coefficient is
\[
 C=-\frac{16384\,2^{-1/4}e^{-i\pi/8}(25-38i)}{42567525}.
\]
The remaining terms consist of one-sided \(|u|^{-1}\), a logarithm, and a bounded error as in the resolved Taylor proof. Their symmetric finite-part pairing on a test shrunk to width \(\eta\), multiplied by \(\eta\), tends to zero (the simple-pole term is at most \(O(1+|\log\eta|)\)); there is no hidden \(1/\eta\) contribution from them.

For an exact smooth test, choose \(b\in C_c^\infty((1/2,1))\) nonnegative, symmetric about \(3/4\), and normalized by \(\int b=1\). Set \(\chi(u)=1-(4/3)\int_0^{|u|}t b(t)\,dt\), and \(\chi_\eta(u)=\chi(u/\eta)\). The test is smooth, nonnegative, even, and compactly supported; since \(\int t b(t)\,dt=3/4\), it vanishes outside \([-1,1]\). Integration by parts in the symmetric Hadamard pairing gives exactly
\[
 \mathrm{FP}\int_{\mathbb R}\chi(u)u^{-2}\,du
   =2\int_0^\infty\chi'(u)/u\,du=-8/3 .
\]

Write the oriented outer density as \(\epsilon^{-9/2}L_\epsilon(u)\,du\,d\epsilon\) with the actual pullback Jacobian. The normalized weight is smooth up to \(\epsilon=0\) near \(u=0\), and \(L_0(0)=-\sqrt2(1+i)/32\). Set
\[
 K_\eta=\lim_{\epsilon\downarrow0}\epsilon^{3/2}
     \left\langle \epsilon^{-9/2}L_\epsilon(u) F^{\rm cap}_\epsilon(u),\chi_\eta \right\rangle_{\rm FP}
       =\langle L_0 f_0,\chi_\eta\rangle .
\]
Its narrow-test coefficient is exactly
\[
 \lim_{\eta\downarrow0}\eta K_\eta
 =-\frac83 L_0(0)C
 =-\frac{4096\,2^{1/4}e^{-i\pi/8}(63-13i)}{127702575}\ne0
\]
per edge. For any fixed sufficiently small test width the weighted cap pairing hence has a nonzero \(\epsilon^{-3/2}\) asymptotic; an additional outer endpoint prescription would be needed to integrate this tested object in \(\epsilon\). This is a **nested** limit with a fixed smooth test held while \(\epsilon\to0\), followed by a characterization as the test width shrinks; it is not an asserted simultaneous cutoff interchange. The exactly reflected cap doubles the coefficient if included with the same profile.

Other physical regions may produce larger or canceling terms in an unlocalized fibre. This result neither settles that full finite-part surface integral nor identifies the extra transverse/endpoint prescriptions with a deformation of the original positive outer contour. The replay checks the exact smooth test normalization, complex coefficient and endpoint exponent; the uniform resolved argument above, rather than the replay, is what justifies the scaling statement.

The [adversarial audit](NEGATIVE_TRANSVERSE_CAP_MIXED_JET_AUDIT.md) checks the independent radial-shift extension: all 60 nominal order-two rows have the same dark-star square and their precursor quotient vanishes identically over the rational shape field before using the star. The cold recursions reproduced this identity and the exact smooth-test coefficient.
