# Lower-slope and critical even-ray radii: the second pole meeting is removable

Canonical mixed \(K_5\), true physical *angular* finite function \(A(T)=D(T)+C(T)\log T\) on fixed rays \(d=\kappa T\). Its even part is \(A_{\rm e}(T)=[A(T)+A(-T)]/2\). No integrated period claim is made.

For \(0<\kappa<1/3\), the intermediate pole meeting at \(2\pi i/(1-\kappa)\) is removable in \(A_{\rm e}\). The later second zero of \(b=1-n\), at \(4\pi i/(1+\kappa)\), gives a genuine square-root singularity. Thus the sharp even-part Taylor radius is \(4\pi/(1+\kappa)\) in this class. At the critical slope \(\kappa=1/3\), all the next collisions coincide at \(3\pi i\); the even function instead has a genuine \(\sigma^2\log\sigma\) term there, and its sharp radius is \(3\pi\). Here \(\sigma\) denotes the distance from the candidate point along the incoming positive imaginary segment.

## 1. Lower-slope contour bookkeeping

Let \(R=2\pi/(1+\kappa)\), \(T_2=2\pi i/(1-\kappa)\), \(T_3=2iR\). These occur in that order after the first upper point \(iR\) when \(0<\kappa<1/3\). The next zero of \(a=1-m\) is still farther away. Work on the right-hand continuation from positive real \(T\). At the first point the exact half-power germ of \(D\) was \(D_*=-i\pi P\), with
\[
 P(T)=\sqrt{\sinh((T+d)/2)}\sqrt{\sinh((T-d)/2)}
\]
continued from its positive real value. Its finite counterpart is
\(A_*=(1+(2i/\pi)\log T)D_*\). On the imaginary axis after the first point,
\[
 A_{\rm e}(i\tau)=\Re[A_{\rm R}(i\tau)-A_*(i\tau)].
\]
This is the previous even-cusp cancellation, and can be continued where the right-hand functions are regular.

Two local contour coefficients of \(C_{\rm R}\) are needed: near \(T_2\) its exact half-power term is \(2P\); near \(T_3\) it has no half-power term. They can be checked at \(\kappa=1/5\) and carried to every lower slope. Indeed at each of the two endpoints the branch/pole meeting is isolated, simple, and the involved poles and branch points distinct apart from the specified pair. The locally nonanalytic closed-period term is an integer residue multiple on the smooth local double cover; it varies only by its continuously chosen sheet under a \(\kappa\)-homotopy in the connected interval \((0,1/3)\). No other branch/pole collision crosses the prescribed continuation paths in this open range. This is the same local contour-deformation principle as for the first cusp.

For the explicit test slope \(\kappa=1/5\), \(n=m^3\) and \(\beta=b/a=1+m+m^2\). In the normalized cut variable \(x=a t,\ 0\le t\le1\), the pole is \(t=\beta\), and the other branch point is \(t=1/a\). Traverse \(T=\epsilon+i\tau\) with positive sufficiently small \(\epsilon\), and \(m=r e^{-i\phi}\), \(r<1\), \(\phi=2\tau/5\). Then
\[
 \Im\beta=-r\sin\phi(1+2r\cos\phi).
\]
The first crossing of the real segment \((0,1)\) occurs at \(\cos\phi=-1/(2r)\) before \(\phi=\pi\); the crossing is below to above, at \(\beta=1-r^2\). The originally upper cut contour must stay above the moving pole, and its difference from the new straight contour is one clockwise loop. With the actual angular normalization, the residue correction is exactly
\[
 +i\, n^{-1/2}m^{-1/4}\sqrt{b(a-b)} .
\]
At \(T_2\) (where \(m\to-1\) from the lower phase side), \(\beta\to1\) from the upper side. The straight cut's endpoint singularity comes from
\(\int_0^\ell \sqrt q/(q+\gamma)dq\) with \(\gamma=\beta-1\), and is the exact germ \(-P\) upon evaluating the analytic endpoint factor at its moving pole. To fix the branch, \(\sqrt\gamma\) has upper-side phase; this is also the phase of the continued root \(\sqrt{\sinh((T-d)/2)}\) up to the positive local factor. Hence the primitive pole \(P\) cancels the straight endpoint germ, while the clockwise correction is \(+2P\) since \(\sqrt{1-\beta}=-i\sqrt{\beta-1}\). This produces the asserted germ.

At \(\phi=\pi\), the pole crosses above to below at \(\beta=1-r+r^2\in(0,1)\), undoing that pole loop. The branch \(t=1/a\) also crosses the segment at this stage, but at the separated point \(1/(1+r)\); keep its detour above that point, outside a fixed neighborhood of the endpoint \(t=0\). This does not add a pole loop at that endpoint. For the approach to \(T_3\) choose \(T=T_3+\epsilon-iM\epsilon\) with \(M>1/\sqrt3\), so at \(\phi\to4\pi/3\) the normalized pole \(\beta\to0\) remains below the local straight endpoint segment (any third crossing is later than this chosen approach). There the straight-cut singularity is \(+i D_{\rm sing}/\pi\) by the same elementary cutoff integral as at the first zero of \(b\). The pole expression now supplies \(-i D_{\rm sing}/\pi\), because the root of \(\sinh((T+d)/2)\) made one full argument winding by this second zero. These cancel and there is no pole loop remaining. Detours around the separated branch point contribute holomorphically at this endpoint. The normalized residue coefficient is unchanged if the approach sector is subsequently deformed.

## 2. Removing the first germ at the two candidates

At \(T_2\), the actual defining integral \(D_{\rm R}\) is analytic: \(a,b\) are nonzero, the collision \(a=b\) is away from its positive integration path, and \(m,n\ne1\). The entire half-power term of \(A_{\rm R}-A_*\) is therefore
\[
 2P\log T-(1+(2i/\pi)\log T)(-i\pi P)=i\pi P.
\]
On the incoming upper imaginary segment between \(iR\) and \(T_2\), \(P\) is negative real: the separate roots have phases \(3\pi/4\) and \(\pi/4\). Thus the full half-power analytic factor disappears from the real even boundary value, proving removability, not merely cancellation of the first coefficient. The conjugate point behaves identically.

At \(T_3\), the true deficit has exact half-power part
\[
 D_{\rm sing}=\frac{\pi}{2}n^{-1/2}m^{-1/4}\sqrt{b(a-b)}
\]
on the right-hand sheet. The continued pole obeys \(P=-iD_{\rm sing}/\pi\), so the continued first germ is \(D_*=-D_{\rm sing}\). Since \(C_{\rm R}\) has no half-power term here, the remaining finite half-power germ is
\[
    [2+(2i/\pi)\log T]\,D_{\rm sing}.
\]
Along the incoming imaginary ray \(T=i\tau\) near \(T_3\), the germ \(D_{\rm sing}\) is positive real; the real part of the multiplier is \(2-1=1\). In fact with \(\varphi=4\pi\kappa/(1+\kappa)\in(0,\pi)\) and \(s=1-T/T_3\) the leading upper even coefficient is
\[
 A_{\rm e}(T)=\text{analytic near }T_3+
               \pi\sqrt{2\pi\sin\varphi}\,s^{1/2}+O(s^{3/2}).
\]
This follows from \(m_0^{-1/4}\sqrt{a_0}=e^{i\pi/4}\sqrt{2\sin\varphi}\) and
\(\sqrt b\sim e^{-i\pi/4}\sqrt{4\pi}\, s^{1/2}\) on the specified side.
No closer remaining parameter collision exists; hence the stated sharp even radius follows.

## 3. Critical slope κ=1/3

Now \(T_3=3\pi i\) and both \(a,b\) vanish there. Put \(T=T_3+\epsilon\), \(d=T/3\). Along the right-side branch the angular defining integral has unchanged \(m,n\) branches after their winding around zero inside the unit disks, while the canonical moving factor gains \(i\). Thus \(D_{\rm R}(T)=i D(\epsilon)\) exactly nearby. The first-germ expression \(D_*=-i\pi P\) is analytic at \(T_3\): both sinh factors have simple zeros there, so their product square root is locally linear. Its finite counterpart therefore does not affect the next log. The same holds for \(C_*\).

The actual logarithmic germs near this joint collision remain proportional: the closed angular period log of \(C_{\rm R}\) is \(i\gamma/\pi\) times the angular log of \(D_{\rm R}\) for one real oriented contour count \(\gamma\), independent of Taylor order. One direct justification uses the annulus between the \(O(\epsilon)\) cluster and a fixed local radius: expand the same Laurent differential on this annulus, and only its exact \(u^{-1}du\) residue gives \(\log\epsilon\). The defining relative path crosses once. The transported closed period crosses an integer number of times with orientation and the normalized \(1/(2\pi i)\) period prefactor. The exterior integrals are analytic; arcs wholly within the cluster admit the analytic rescaling \(u=\epsilon w\), since at \(\kappa=1/3\) the rescaled branch and pole limits are distinct. Such arcs and short loops have no \(\log\epsilon\). This proves the proportionality, including its common coefficient at all degrees, without assigning a topological count in advance.

On \(T=i\tau\), \(\sigma=3\pi-\tau\downarrow0\), \(\epsilon=-i\sigma\), the coefficient of \(\log\sigma\) in \(D_{\rm R}\) is
\(-i C(\epsilon)=-\sigma/2-i\sigma^2/72+O(\sigma^3)\),
using the exact moved first and second logs on \(d=\epsilon/3\).
The exact even multiplier
\(C_{\rm e}(i\tau/3)=2Q(\sin^2(\tau/6))/\pi\) has leading real log term
\(\sigma^2\log\sigma/(36\pi)\). The first half-germ correction is analytic at this point, so comparing the two real log coefficients forces \(\gamma=2\). In the finite part their common multiplier is consequently
\(1+(2i/\pi)\log(i\tau)=(2i/\pi)\log\tau\). Its real part annihilates the leading real \(\sigma\log\sigma\) in \(D_{\rm R}\) but not the next imaginary term. The critical even finite boundary coefficient is therefore
\[
 \frac{\log(3\pi)}{36\pi}\,\sigma^2\log\sigma ,
\]
nonzero. There are no other earlier candidate collisions after the already removable first one, proving the claimed sharp radius at the critical ray.

