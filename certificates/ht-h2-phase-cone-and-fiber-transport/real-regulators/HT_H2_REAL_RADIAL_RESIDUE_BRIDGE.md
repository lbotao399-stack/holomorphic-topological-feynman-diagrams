# The real radial residue despite vanishing intrinsic complex residues

At a transverse doubled-star joint point the holomorphic form on U=p²,V=q² has even Laurent powers in p and q, so neither intrinsic complex normal supplies a simple-pole residue. The inward real chain instead has an exceptional radial face. Work in the already specified compatible transported angular charts, with smooth test or cutoff, and denote the real radius by r. Expand the actual signed numerator and stars as
```
N=r^6(N6+r N7+r² N8+...),
U=r(U1+r U2), V=r(V1+r V2),   nu=11/2.
```
The real three-dimensional measure contributes r² dr d omega. Thus the first three radial density powers are r^-3, r^-2, r^-1, even though the intrinsic complex normal residues vanish. Off the angular zeros, with u=U2/U1 and v=V2/V1, their angular coefficients before any extra smooth test are U1^-nu V1^-nu times
```
F0=N6,
F1=N7-nu(u+v)N6,
F2=N8-nu(u+v)N7+
   [(143/8)(u²+v²)+(121/4)uv]N6.
```
For test f=f0+r f1+r² f2 the quadratic coefficient is f0 F2+f1 F1+f2 F0, with the angular chart density included. The formulas mean angularly continued distributions when evaluated at the angular zeros, not ordinary integration across them. The powers are scaling orders of the real inward density, not poles in p or q.

## Residue and finite term for a symmetric physical-star scale

Let B_j(lambda) be the continued angular pairing of the first radial coefficients after extracting r^(2lambda) from the symmetric |UV|^lambda regulator, with the selected branch and fixed tests. The angular continuation is regular at lambda=0 in these joint charts. For the local interval 0<r<epsilon the jth term integrates to
```
B_j(lambda) epsilon^(2lambda+j-2)/(2lambda+j-2),   j=0,1,2.
```
Only j=2 has a pole at zero: the residue is B_2(0)/2. Its constant term is B_2(0) log epsilon + B_2'(0)/2. The j=0,1 terms are power-subtraction terms. Terms beyond the quadratic jet are radially integrable after angular continuation in a neighborhood of zero. Thus a real radial logarithmic coefficient can be nonzero while the complex meromorphic form has no intrinsic simple-pole residues. In particular the carried slit matters: at the certified anchor the matched vertical constant-test B_2(0) vanishes, while the horizontal one does not.

## What changing coordinates or schemes can do

- **Pure coordinate relabeling for the same regulator:** let rho=r D with D>0 smooth, retain the actual test, branches, domain and intrinsic |UV|^lambda. Then the entire diagonal regulated pairing is unchanged by coordinate substitution. To separate its components, use independent radial sigma and normalized angular factor |(U/r)(V/r)|^lambda. The rho prescription pulls back via the factor D^(sigma-2lambda). If R(lambda) is the sigma-residue and H(0,0) the independent iterated radial finite part, and L is the original angular/radial residue of the density multiplied by log D at lambda=0, then
```
R_rho(0)=R_r(0),  H_rho(0,0)=H_r(0,0)+L,
R_rho'(0)=R_r'(0)-2L.
```
These identities follow by expanding D^sigma at lambda=0 and D^(-2lambda) at sigma=0. The diagonal finite part H+R'/2 remains invariant; the two pieces need not. This uses a fixed cutoff/domain under pullback, not an independent change of test at the exceptional face.

- **Smooth regulator multiplier at fixed slope:** multiplying by exp(lambda g) for a smooth g does not change the pole coefficient, but shifts the diagonal constant by one half of the angular pairing of the r² jet of B(r,omega,0)g(r,omega). In particular replacing |UV|^lambda by (|UV|/Lambda)^lambda shifts the constant by -(B_2(0)/2) log Lambda. This is not a change of branch.

- **Different radial slope:** a regulator |U|^(alpha lambda)|V|^(beta lambda), with alpha,beta nonnegative, alpha+beta>0, has radial denominator (alpha+beta)lambda in the quadratic term. For the same angular prescription at lambda=0, its residue is B_2(0)/(alpha+beta), but the derivative of its angular family in the constant can also differ. In particular |V|^lambda alone is not the symmetric scheme. This statement uses the joint angular regularity at zero, including the signed order-five U-pole estimate.

- **Test or branch change:** changing the test or cutoff through quadratic radial order can change B_2(0) via the explicit jet formula; changes supported at positive r do not. Changing the slit can change the off-divisor angular density and hence B_2(0) itself, not merely change a finite contact normalization. Such a branch change is not represented by a smooth regulator multiplier or positive coordinate relabeling.

This bridge compares exact local density homogeneities and regulated pairings with fixed branch data. It does not select the physical Gaussian cycle or a globally welded real contour. No computation or publication is involved.
