# Nodal monodromy of the auxiliary H2 contact curve

The actual signed local vertical contact produces elliptic double covers for A!=1. At A=1, E=1/2 the first star quadratic becomes a double root at t=i, away from the marked positive-real integration arcs, and the normalized curve is a conic. Continue the marked endpoint sheet from t=1 along t=exp(i theta), 0<=theta<=pi/2. There Q_e(t)/t=e 3 sqrt(2) cos(theta)-2i(1+sin(theta)), so the compatible lower-half root reaches y(i)=+2 on each conic. Orient the lifted circle about the colliding pair positively in t and use that normalization sheet.

Divide the signed one-edge longitudinal differential by pi. Its positively oriented colliding-cycle period has the exact limit
```
V(1)=2 pi i g (p0+q0 M),   g=-8^7 sqrt(32)/3,
p0=sqrt(2)[10278104829/12578413021757440
               + i*224971654823/264146673456906240],
q0=-sqrt(2)(10158872313+i*24365829091)/17609778230460416.
```
Here M is the compatible Euler master at T=-i/2. The exact local Laurent checker gives opposite scaled residues on the two halves; the contour scalar also changes sign, so the displayed limit is the same on the designated sheets. It is nonzero. Reverse the sign for the opposite sheet or orientation, and multiply by pi for the undivided differential. This is the one-edge auxiliary period, not the half-residue of a radial regulator or a reflection-doubled contact.

A simple discriminant zero gives one nodal Dehn twist. Orient the dual cycle beta so positive monodromy is beta -> beta+delta. Its auxiliary period consequently has logarithmic term V(A) Log(s(A))/(2 pi i) for a local nodal smoothing parameter with simple zero, modulo a single-valued punctured-disc term. For a relative path ending at marked analytic lifts outside the neck, the change is intersection with delta times this same closed cycle, modulo pole meridians whose periods vanish for the separated second-kind differential. The stipulated marked contact paths avoid the nodal disk and have zero intersection, so their independently proved analyticity through A=1 is consistent with the nonzero auxiliary jump. Endpoint labels alone do not uniquely select the marked chain, and no physical Gaussian contour is identified.

## Dependence on E along the same labelled nodal family

For every fixed E>0 at A=1 the same normalization can be used with
```
Q_e(t)=(-1+e sqrt(2)(1+E))t²-2it+(1+e sqrt(2)(1+E)),
Q_e(i)=4.
```
Its discriminant is -8(1+E)², and the two roots remain distinct and separated from t=i. The same quarter-arc calculation, now with e 2 sqrt(2)(1+E) cos(theta) in the real part of Q_e/t, reaches y(i)=+2 without a branch reset. Thus the labelled collision and sheet continue throughout positive E. Local Laurent coefficients at t=i are real analytic in E on this interval: the finite signed jet coefficients and Q_e Taylor coefficients vary rationally, the star normalization has a nonzero positive power of E with fixed phase, and the compatible master remains the analytic positive-E germ. The residue is nonzero at E=1/2 by the exact certificate, so its zeros on this connected real interval are isolated if any. The same argument applies to both labelled sides; away from the union of these exceptional values and for A sufficiently close to one, the auxiliary jump remains nonzero. This is a generic statement only in this fixed positive-E labelled degeneration, not when E approaches zero, the contour family changes, or another slit is chosen.

## Dependency pins

These are checksums of the proof notes and exact Laurent result used above, not new evaluations.

- Anchor marked-path analyticity and nodal normalization: 9a04a04c009c5733119af2ae1f79fbf4acf73a3984ff3816ad82aa6db53443b1.
- Colliding-cycle period and nodal monodromy: c098939ada07d1685c6837b5b919c792262ac50752006180f55ead726e16a906.
- Auxiliary dual logarithm and normalization audit: 817ac3b84b859e16ee03fd3959ad5f109d2d16e22e0baa11f3ab8dadf3c5d539.
- Marked relative-cycle fingerprint: 38e80e81576aecb1f8c2147456271aa7e78e8c75e7a9bb5fd91dc8142fd47f09.
- Exact anchor Laurent checker: 96b79ff47bb20515a4133bf3edcf30ef12c73187fe526cd385e5cd185d7a6be9.
- Exact anchor Laurent output: ad4a2c97129a4849f828f2b90a5b0f404eab54d290759541a19a77f099a2d670.

The [anchor calculation](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/183bf7f4741ba4bca7a4f1a0aaa7f66f9ead8797/certificates/ht-h2-vertical-contact-anchor/EXACT_ENDPOINT_CONTACT.md) is the established normalization point. This packet distinguishes the marked local arcs from auxiliary closed cycles; it does not extend the marked arcs to a physical Gaussian contour.
