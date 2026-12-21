# Smooth rank-three flux on two K3 surfaces

With no space-filling membranes the curvature charge is [24](k3.md#clifford-eigenvalues-and-tensor-calculation). Take the integral class $G=T_{\mathrm{M2}}G_4/(2\pi)$ with two legs on each K3 and
$$
 G=G_1+G_0,\qquad
 G_1=\operatorname{Re}(\gamma\Omega_1\wedge\overline\Omega_2)\ne0,
 \qquad \operatorname{rank}G_0=1 .
$$
Here $\Omega_i$ are the holomorphic two-forms and $G_0$ pairs primitive $(1,1)$ classes on the two factors. This is [Aspinwall and Kallosh (3)–(4)](https://arxiv.org/pdf/hep-th/0506014#page=2) with integrality imposed on the total as in [Braun, Kimura and Watari §5.1.2](https://arxiv.org/pdf/1401.5908v1#page=40). The rank is that of the map by intersection. The count below concerns smooth M-theory metrics, with Kähler classes allowed to vary. It imposes no elliptic fibration or gauge group.

Write $a_i,b_j$ for the signed diagonal entries of the map between intersection-orthonormal frames in [Braun et al. (3.4)](https://arxiv.org/pdf/0811.2416v2#page=15). The three positive directions consist of the Kähler line and the real period plane. The nineteen negative directions are anti-self-dual. Choose signs so that
$$
 a_1=0,\qquad a_2=a_3>0,\qquad b_1>0,\qquad b_2=\cdots=b_{19}=0 .
$$
The orthogonality, equal norms of the two parts of $\Omega_i$ and primitivity give precisely these entries. The flux charge is $q=\int G^2/2=a_2^2+b_1^2/2$. At $q=24$ the possible masses and integral levels have **61 distinct combinations**.

| $a_2^2$ | $b_1^2$ | Integral level types | Massless metric fields |
|---:|---:|---:|---:|
| 2 | 44 | 2 | 38 |
| 4 | 40 | 4 | 38 |
| 6 | 36 | 7 | 38 |
| 8 | 32 | 11 | 38 |
| 10 | 28 | 3 | 38 |
| 12 | 24 | 8 | 38 |
| 14 | 20 | 2 | 38 |
| 16 | 16 | 14 | 40 |
| 18 | 12 | 3 | 38 |
| 20 | 8 | 6 | 38 |
| 22 | 4 | 1 | 38 |

[Unequal entries and all levels](rank_three.log) · [Equal entries, unbounded period lattices and two additional moduli](resonance.md)

## The harmonic spectrum

Use the [Maxwell equation and metric kinetic term](k3_mass.md) in the external product metric, at leading order at large volume with fixed periods. In units of $(2\pi\ell_p)^6/(V_1V_2)$ for squared masses, the eigenvalues are

| Fields | Squared mass | Multiplicity |
|:---|---:|---:|
| Vectors | $0,\ a_2^2,\ b_1^2$ | $38,\ 4,\ 2$ |
| Metric | $0,\ a_2^2,\ b_1^2$ | $38,\ 72,\ 2$ |
| Metric | $(a_2-b_1)^2,\ (a_2+b_1)^2$ | $2,\ 2$ |

Each active pair of photons has off-diagonal mass entries equal in magnitude after canonical kinetic diagonalization. They are the corresponding $a_i$ or $b_j$ times $(2\pi\ell_p)^3/\sqrt{V_1V_2}$, with opposite helicities in each pair.

For the scalar calculation choose a positive direction $i$ and a negative direction $j$, then boost the positive planes on the two K3 surfaces by angles $z,w$ in these directions. The tensor coefficient on the negative pair is $-b_j$ since the diagonal entries refer to the map after intersection. In the new frames its two mixed coefficients are the off-diagonal entries of
$$
 \begin{pmatrix}\cosh z&-\sinh z\\-\sinh z&\cosh z\end{pmatrix}
 \begin{pmatrix}a_i&0\\0&-b_j\end{pmatrix}
 \begin{pmatrix}\cosh w&-\sinh w\\-\sinh w&\cosh w\end{pmatrix}.
$$
Only these coefficients are anti-self-dual on the product. The potential $\frac12\int(G\wedge *_8G-G\wedge G)$ is their sum of squares,
$$
 \frac{(a_i-b_j)^2}{2}\sinh^2(z+w)
 +\frac{(a_i+b_j)^2}{2}\sinh^2(z-w).
$$
The kinetic term is $-|\partial z|^2-|\partial w|^2$. Distinct pairs have orthogonal first variations in the anti-self-dual tensor product slots. Half the Hessian is
$$
 \begin{pmatrix}a_i^2+b_j^2&-2a_i b_j\\-2a_i b_j&a_i^2+b_j^2\end{pmatrix}.
$$
The $3\cdot19$ blocks and two volume directions give all 116 metric fields. The trace of the scalar squared masses in the displayed units is $76a_2^2+6b_1^2=64a_2^2+12q$. For $q=24$ away from equality the lightest nonzero value over all backgrounds is
$$
 (\sqrt{14}-\sqrt{20})^2=34-4\sqrt{70}.
$$
This follows by comparing the two neighbors of $16$ and the smallest individual square. The exact [Hessian and gap check](resonance.py) also tests all ten rows. No nonharmonic spectrum or higher-derivative mass correction is included.

## Integral levels and parity

Let $L_i$ be the intersection of the real rank-three image on the indicated K3 with its full integral second cohomology lattice. It is primitive of signature $(2,1)$. Use $N$ for the coefficient matrix of $G$ in bases of $L_1,L_2$. It is integral since each basis can be extended to an integral basis of the full lattice. The [cubic action](k3_levels.md#integral-normalization) and unimodularity give the level form on the quotient by the 38-dimensional radical,
$$
 \begin{pmatrix}0&-N\\-N^{\mathsf T}&0\end{pmatrix}.
$$
Each type in the first table is the Smith triple $d_1\mid d_2\mid d_3$ of $N$. Independent integral bases give three hyperbolic blocks with off-diagonal entries $-d_i$. The discriminant group has each cyclic factor twice. These invariants also distinguish the forms under general integral changes of basis. The calculation concerns the classical gauge reduction, before dynamical screening.

Use $Q_{L_i}$ for the intersection matrices. The product $P=NQ_{L_2}N^{\mathsf T}Q_{L_1}$ has characteristic polynomial
$$
 (x-a_2^2)^2(x-b_1^2).
$$
For distinct roots their different multiplicities force rationality, hence integrality. At equality the same follows by the trace. Both factors of $P$ are even symmetric integral matrices. Modulo two write their off-diagonal triples in positions $23,31,12$ as column vectors $u,v$. The adjugates modulo two are $uu^{\mathsf T},vv^{\mathsf T}$. Thus
$$
 q=\tfrac12\operatorname{tr}P\equiv u^{\mathsf T}v,\qquad
 a_2^4+2a_2^2b_1^2=\operatorname{tr}(\operatorname{adj}P)
 \equiv(u^{\mathsf T}v)^2\pmod2.
$$
Consequently $a_2^2\equiv q\pmod2$ and $4\mid b_1^2$. At charge 24 this leaves precisely the eleven displayed candidates.

## Unequal entries

If $a_2^2\ne b_1^2$, the period planes are rational eigenspaces, so the surfaces have Picard rank twenty. Let $T_i$ be the integral lattice in each period plane and $r_i$ a primitive generator of the perpendicular line in $L_i$, with $r_i^2=-s_i$. Smoothness requires even $s_i\ge4$. Indeed the Kähler class is perpendicular to $L_i$, and a $(1,1)$ root of square $-2$ would have zero area. Conversely every even $L_i$ constructed here embeds primitively in the K3 lattice. For its Gram matrix take an integer matrix $C$ with $C+C^{\mathsf T}=Q_{L_i}$ and use the graph with columns $\binom{I}{C}$ in three hyperbolic planes. In the complement of signature $(1,18)$ a positive Kähler line can be chosen off every root hyperplane with nonzero projection there. Inside $L_i$ the only remaining candidate roots lie on $\mathbb Zr_i$, which has none. The marked [K3 period and chamber description](https://arxiv.org/pdf/1401.5908v1#page=13) gives a smooth metric. Orient the two period planes to make the scaled positive isometry complex linear. This realizes the primitive $(2,2)$ flux. Both determinant signs must be considered when the chosen binary bases are unoriented.

In integral bases write $Q_i$ for the Gram matrices of $T_i$, with $D_i=\det Q_i$. Both $T_i$ and $\mathbb Z r_i$ are primitive. Projection modulo $\mathbb Zr_i$ identifies the quotient of $L_i$ by their sum with a cyclic group, of order $g_i$. In the basis of $T_i$ choose the integral column $w_i$ so the extra generator is $(w_i+r_i)/g_i$. Primitivity, integrality and evenness give
$$
 \gcd(g_i,(w_i)^1,(w_i)^2)=1,\quad
 g_i\mid s_i,\quad Q_iw_i\equiv0\pmod{g_i},\quad
 w_i^{\mathsf T}Q_iw_i\equiv s_i\pmod{2g_i^2}.
$$
In particular $g_i\mid D_i$. Acting on this generator by the integral product of the flux map and its adjoint, then subtracting $a_2^2$ times the generator, gives $(b_1^2-a_2^2)r_i/g_i$. Hence
$$
 g_i\mid |b_1^2-a_2^2| .
$$

Choose the sign of $r_1$ so $G_0=(t/d)r_1\otimes r_2$ with $t,d$ positive and coprime. Since $r_i$ are primitive, $G_0$ has denominator $d$ in the full product lattice. So does $G_1$ by integrality of the total. Write its matrix on the two $T_i$ as $W/d$. In the glued bases the full tensor is
$$
 N=\frac1d\begin{pmatrix}
 W+t w_1w_2^{\mathsf T}&-t g_2 w_1\\
 -t g_1 w_2^{\mathsf T}&t g_1g_2
 \end{pmatrix}.
$$
The last row and column force $d\mid g_i$ by the primitivity conditions. The top block gives $d\mid\det W$. The two squares then require
$$
 b_1^2=t^2(s_1/d)(s_2/d),\qquad
 WQ_2 W^{\mathsf T}=a_2^2d^2Q_1^{-1},\qquad
 |\det W|=\frac{a_2^2d^2}{\sqrt{D_1D_2}} .
$$
Thus $(D_1/d)(D_2/d)$ is the square of a divisor of $a_2^2$. These bounds are finite for each unequal pair.

The [first enumeration](rank_three.py) uses reduced even binary forms $[a\,b\,c]$ with Gram entries $2a,b,2c$ and $0\le b\le c\le a$. It solves the first row norm of $W$, then the mutual pairing and both determinants for the second row. A simultaneous sign change of $W$ and $w_1$ preserves the test and levels. The full integral level matrix of size 44 is checked for a witness of every mass and level combination.

In the [second enumeration](rank_three_hnf.py) take $D_1\le D_2$. The map $Y=W^{\mathsf T}Q_1/d$ sends $T_1$ integrally into $T_2$. Choose a basis of $T_1$ to make its image matrix upper triangular in Hermite normal form. Then
$$
 Y^{\mathsf T}Q_2Y=a_2^2 Q_1,\qquad
 W=d\,a_2^2Y^{-1}Q_2^{-1},\qquad
 m=\det Y=a_2^2\sqrt{D_1/D_2}\le a_2^2.
$$
The reverse map $a_2^2Y^{-1}$ is integral, so both diagonal entries divide $a_2^2$. Put $l=|\det W|/d$. Then $D_1=dm/l$, $D_2=da_2^4/(ml)$ and $l$ divides both $m$ and $a_2^4/m$. Enumerate $Q_2,Y$ first and recover $Q_1,W$ by the displayed equations. Generate the gluing classes from the two columns of each adjugate modulo its determinant. Test the norms and compute the levels by integer minors. This enumeration does not impose $g_i\mid|b_1^2-a_2^2|$ when generating the gluing classes. It checks it afterwards.

[All 1,273 records agree](rank_three_hnf.log) through $q=24$, keyed by the two squares, levels, denominator and unordered pair of unoriented reduced period forms. There are 435 such period pairs across charges and 148 at charge 24. For $q<24$ the tadpole requires $24-q$ additional membranes. These counts classify the stated data, without counting markings, embeddings or choices of Kähler forms.

At $q=24$ the largest denominator in this unequal case is 42. A witness with $(a_2^2,b_1^2)=(2,44)$ is
$$
\begin{aligned}
 T_1&=[11\,2\,2],& (s_1,g_1,w_1)&=(84,42,(2,41)^{\mathsf T}),\\
 T_2&=[21\,0\,1],& (s_2,g_2,w_2)&=(924,42,(41,21)^{\mathsf T}),\\
 W&=\begin{pmatrix}2&0\\-1&21\end{pmatrix},&
 N&=\begin{pmatrix}2&1&-2\\40&21&-41\\-41&-21&42\end{pmatrix},\qquad t=1 .
\end{aligned}
$$

~~~sh
python3 -IB rank_three.py | cmp - rank_three.log
python3 -IB rank_three_hnf.py | cmp - rank_three_hnf.log
~~~
