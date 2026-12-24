# The first two exterior degrees in the absolute obstruction

At order $k\ge7$ put $T=2k-3$. Work at ordinary degree $T+12$ and principal weight $5T$ with support on $F_0=0$, on the open where the linear pencil $F_1$ has map rank at least four. The [regular frame inclusion](mixed-gluing.md) and [frame filtration](mixed-support.md#the-frame-cohomology) test this group with the regular scalar complex, in every frame degree $h$. No relative lift is assumed.

Use $n$ for the number of scalar exterior coordinates $c_{p,s}$ and $e$ for their total excess together with that of the commuting coordinates $h_{j,r}$. The scalar differential raises $n$ by one, lowers $e$ by one and preserves the scaling weight $S$. In particular the cohomology splits by $n+e$ and $S$. The required terms have
$$
 S=5T,\qquad e=4T-4+h,\qquad
 h\in\{0,5,7,9,12,14,16,21\}.
$$
The [individual weights](mixed-support.md) give $n=2S-e\bmod 4$. Since $T$ is odd, the full list is

| $n$ modulo four | $h$ |
|---:|---|
| 0 | 14 |
| 1 | 5, 9, 21 |
| 2 | 0, 12, 16 |
| 3 | 7 |

**The entries $n=0,1$ vanish in every indicated frame degree for every $k\ge7$.** The result applies to the whole group on the open, allowing any representative of the physical obstruction. To check that there really are cochains to exclude, at $(T,h)=(13,14)$ the monomial $h_{15,3}$ has $(e,S)=(62,65)$. For $n=1$ the three monomials
$$
 c_{2,0}h_{8,10},\quad c_{2,0}h_{11,6},\quad c_{2,0}h_{26,6}
$$
occur at $(T,h)=(11,5),(11,9),(23,21)$, respectively.

## The polynomial condition

Invert $a=h_{0,2}$ in the regular scalar complex. At $n=0$ there are no incoming boundaries on either side, and localization is injective on polynomials. At $n=1$ use the [scalar localization argument](mixed-tower.md#exterior-degree-one-of-the-ordinary-scalar-complex). If a primitive has highest pole $a^{-m}$ with coefficient $f$ independent of $a$, the [transverse action](mixed-moment.md#the-transverse-coordinate) gives
$$
 [a^{-m-1}]D(a^{-m} f+\text{lower poles})
             =-6m c_{2,0}h_{0,3} f .
$$
Here $D$ is the scalar differential and $f$ has exterior degree zero. The polynomial algebra is a domain, so for $m>0$ and $f\ne0$ this coefficient cannot vanish. A regular boundary after localization was already a regular boundary before localization.

On the [punctured frame](mixed-gluing.md#the-punctured-frame), the vertical generators $c'_p$ have excess $4p-3$ and weight $5p$, and the Laurent one-form $dr/r$ has excess $-1$ and weight zero. Since $T>0$, degree zero is empty and the only possible degree-one class is $c'_T$. Its excess is $4T-3$. Equality with $4T-4+h$ requires $h=1$, absent from the frame table. This proves the assertion. The argument does not require an extension of $c'_T$ across $a=0$.

At $n=2$ a one-exterior primitive can already contain $c_{2,0}$. Multiplication by this generator is then no longer injective. The [curvature calculation](mixed-tower.md) controls the relative image in this sector. The [regular three-square comparison](mixed-three-square.md) removes $n=2$ in all three frame degrees for the image of the global absolute group at every order. It uses the extra supported translation before fixing the mixed representative. At $n=3$ the [positive Witt calculation](mixed-positive-witt.md) removes the global image in the only frame degree, seven. These arguments do not determine the whole kernel defined on the mixed open.

Run `python3 -IB mixed-low.py | cmp - mixed-low.log` for the two weight checks and the list of frame degrees. The localization argument gives the uniform vanishing.
