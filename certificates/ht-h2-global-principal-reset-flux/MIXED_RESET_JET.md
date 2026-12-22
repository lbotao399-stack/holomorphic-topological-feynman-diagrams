# Mixed reference-reset jet at the symmetric complex target

Let a=i+w, b=−a/(1+a), f=ab−b, and J00=2π/1287. Keep the auxiliary analytic reference-cut label g independent of w. The normalized signed reset
R(g,w)=[T(g,w)−T(0,w)]/(8 J00 g)
has holomorphic extension at g=0, and c01=∂wR(0,0). The reflection swaps the two star branches and doubles their common contribution; it leaves both g and w fixed. The result below is about reference transport, not the off-real detuning limit or deformation of the physical contour.

On the reflected half use m=(x+z)/2, λ=(z−x)/(2m), n=(1+λ)m, and the fixed center cut y=m(1−λ²). In the normalized source coordinates D=(x−z)/(2m), E=y/m−1, this means D=−λ, E=−λ². The two corner charts (1−n,λ)=(r,rj) and (rj,r) have X=1+(1−r)j and Y=j or 1, respectively, so W=X−iY. The single-target signed-cut identity ∂gT=−8i J00 M therefore gives R(0,w)=−i M(0,w), with no averaging factor 1/2 in the w derivative. The denominator of M(0,w), besides the known real weight factors, is Z(w)^(11/2) with Z(w)=f(fX−aY). This identity uses the local analytic lift anchored to W at w=0: X≥1 and 0≤Y≤1, and the ratio Z(w)/W stays near one for small w. No re-assignment of argument at the principal cut occurs. Since f=−a+2−2/(1+a), f(0)=1, f'(0)=−1−i, one finds
Z'(0)=2(−1−i)X−(2−i)Y.

The source derivative table is the exact holomorphic w jet of the known normalized lower source at fixed (m,D,E). It is NOT a secant, and it does not differentiate the reference cut. For an independent precise recipe: in every canonical k=l=0 row replace the six linear factors and normalized U,V by dual numbers (value at w=0, derivative in w). The first three pairs are (i(1+D),1+D), ((−1−i)(1+E),i(1+E)), and (1−D,0), and the three complementary pairs replace each 1+D, 1+E or 1−D by its affine complement, i.e. 1−m(1+D), 1−m(1+E) or 1−m(1−D). The second linear factor uses 2b, and its derivative is i; compensate the doubled b by the exact power of 2 row by row. If S=Sre+i Sim is either normalized center star U or V, its dual derivative is Sim−(1+i)Sre. Here Ure=D(1+E), Uim=−E−D², Vre=−D[1−m(1+E)], Vim=(1−m)E−mD². Equivalently write S(w)=f(w) Sre+a(w) Sim and differentiate at a=i. The canonical compilation scales the coefficient of a row whose b slot exponents are j,n by 2^(6−j−n) and exports with common denominator 64. The 903 resulting derivative rows are saved in the centered derivative TSV. After substitution (m,D,E)=(n/(1+λ),−λ,−λ²), clear (1+λ)^6, divide λ^10(1−λ)^5, switch to the corner charts and divide r^8. This is precisely C_w, whereas the same operations on the value give C0. The replay hard-asserts both factor divisibilities and reconstructs C0 from the independent center Q table.

The only resulting derivative integrands are
∂wM(0,0)=Σ_charts ∫ r^(7/2) n^(7/2) sqrt(1−λ) [C_w W−(11/2) Z'(0) C0]/[64 (1+λ)^15 W^(13/2)] dr dj.
The fixed-chart exchange of derivative and integral follows from the known integrable analytic cut-derivative envelope (apply interior Cauchy to the pointwise source times its known denominator). In the replay the numerator is multiplied by conjugate(W)^6; the remaining inverse square root is evaluated via its positive-real branch, with ratio of imaginary and real parts Y/(|W|+X) and positive multiplier sqrt((|W|+X)/2)/|W|^13. Real c01 equals imaginary ∂wM; imaginary c01 equals imaginary −i∂wM. The scalar code uses the corresponding identity for each projection, not a complex phase estimate from only one component.

The exact component intervals, in units 10^−12, are
Re c01 in [−7462517633881,−669684580013],
Im c01 in [−33513403201050,−3199639136120].
Both are strictly negative. The signed bounds include both complete corner charts; no pointwise sign is claimed. 

Run both commands with Python, NumPy and SymPy:

    OPENBLAS_NUM_THREADS=1 python3 reset_c01_replay.py source.tsv source_w.tsv cut_coefficients.tsv 10 Re
    OPENBLAS_NUM_THREADS=1 python3 reset_c01_replay.py source.tsv source_w.tsv cut_coefficients.tsv 8 Im

The directed replays are independent of the finite-shift meshes. The center source, its exact first derivative, and cut polynomial are all SHA-pinned. Both component intervals were reproduced in a fresh exact run.
