# Only five source profiles at the next rotation pole

Keep the [simple passive factors and three higher jets](mixed-rotation.md) at output weight $55$ and degree $20$. The rotation pole is denoted by $u$. Take the quotient retaining **all poles $u\ge5$** together. Its noncube cohomology at count three vanishes. At pole four the count-three group has dimension at most five, with at most one class for each of
$$
       (4,5,16),\quad(4,8,13),\quad(5,7,13),\quad
       (5,10,10),\quad(7,8,10).
$$
These are degrees of the three higher jets on the overlap.

Consequently the connecting map from the entire quotient $u\ge3$ to pole two has rank at most five on this graded piece. Indeed the vanishing removes the poles above four by a boundary, keeping all induced lower terms. The subquotient at pole three has [zero connecting map](mixed-rotation.md). The remaining map factors through the image at pole four. This argument does not yet include deeper $f,h$ poles or the two varied differentials of the [coupled inputs](mixed-four.md).

## Counting the overlap source

Use $V=D(I)\cup D(J)$ in the noncubes $U$, with complement $Z$. At a single pole the [support map](mixed-trace.md#supported-coefficients) gives
$$
     0\longrightarrow H^3(U)\longrightarrow H^3(V)
           \longrightarrow H_Z^4(U).
$$
The same holds with several consecutive rotation poles by their filtration. The weights for the simple passive poles are
$$
 \sum_{i=1}^3 n_i=37-3u,\qquad m=2u-5,\qquad N=19-2u .
$$
The minimum degree of each jet is four, so $u\le8$.

For fixed jet degrees take the punctured parameter plane with coordinates $I,J$ of weights two and three. On its two principal opens let $M$ denote the graded module of shear invariant transverse functions of the prescribed jet profile with the common residues suppressed. Keep fixed the character equation $p-2q=-14$ of the [overlap calculation](mixed-trace.md#rows-from-the-overlap) and grade by cubic degree. Then $H^3(V)=H^1(M)_m$ by the two affine contractions. In fact the contraction at degree two gives the transverse functions, and the only additional degree is the Čech degree. Localization at $I,J$ preserves these modules.

After inverting $d$ the basis over the parameter plane consists of the products
$$
            d^{-14}\prod_{i=1}^3\Phi_{n_i,v_i}.
$$
This is the normalized [polynomial basis](singular-transition.md#transition-matrices-over-the-punctured-plane) after removing $c$ by shear. Count unordered products at repeated degrees, keeping distinct basis elements of equal weight separate. Thus $M$ embeds in a free graded module $B$ on these products. The quotient is supported at $J^2=4I^3$ because $27d^2\Delta=J^2-4I^3$. For a product put $w=m+14-\sum_i v_i$. Its contributions to $H^0(B)_m$ and $H^1(B)_m$ count, respectively,
$$
       2i+3j=w,\quad i,j\ge0,
       \qquad
       2i+3j=-w,\quad i,j\ge1.
$$
They are the regular and negative Laurent words on the two opens.

### The tests at $d=0$

There $c\ne0$ on $V$. Use the grading to set $I=1$ and shear to set $b=0$ near $c=1$. This is a formal slice since the derivative of $b$ along the shear is $-2c$. Now $c=1$ and $J=2+27ad^2$. The other sign of $c$ is obtained by the weight action $-1$ on this slice.

At $a=d=0$ the cubic is $yt^2$. In degree $n$ the [binary gauge columns](singular-transition.md#the-binary-gauge-action) have individual $y$ powers
$$
        r\quad(2p+3r=n+2),\qquad n-1-2q
                      \quad(0\le3q\le n-2).
$$
Indeed the first recurrence preserves the $y$ power $r$ in the Hamiltonian output and the second family is $-y^{n-2-3q}(yt^2)^q(2yt)$. All columns are nonzero by [exactness on noncubes](mixed-simple.md#exactness-on-vectors). The exponents within each list are distinct and the two lists have opposite parity. Retain their complement in $0,\ldots,n$. Setting the covered coefficients to zero therefore gives transverse coordinates near this cubic, in particular at the generic point of $d=0$.

On a retained monomial of indices $h_1,h_2,h_3$ a section of $B$ has coefficient
$$
                 d^{\sum_i h_i-14} F(J).
$$
Here $F$ is obtained from (2) in the [trace formula](mixed-trace.md#rows-from-the-overlap) at $I=c=1$, with the powers of $d$ removed. Regularity means that the Taylor coefficients of $F$ at $J=2$ through order $q_h-1$ vanish, where
$$
          q_h=\max\left(0,\left\lceil
                    \frac{14-\sum_i h_i}{2}\right\rceil\right).
$$
Indeed $J-2=27ad^2$ and $a$ is free. The test is sufficient as well. The retained coordinates determine a regular kernel section in the localized transverse basis whenever these coefficients have no pole. An ordinary rational coefficient on the smooth cubic open with possible pole only at $d=0$ then extends by regularity in codimension one.

Hence in fixed weight the sections of $B/M$ inject into these Taylor data. To see this for a quotient section, lift on $D(I)$, which contains its entire support in the punctured plane. Two lifts have the same Taylor data. Vanishing at $I=1,J=2$ gives vanishing on the support by homogeneity, including $J=-2$ at $I=1$. In particular
$$
       \dim H^0(B/M)_m\le\sum_h q_h .
$$
The [calculation](mixed-rotation-source.py) tests the regular words in $H^0(B)_m$ on the same Taylor data and verifies full column rank over the rationals. Thus $H^0(M)_m=0$ on these profiles. The exact sequence of the inclusion $M\subset B$ gives
$$
       \dim H^3(V)\le \dim H^1(B)_m+\sum_h q_h-\dim H^0(B)_m .
$$

## The simultaneous rank

The [replay](mixed-rotation-source.log) gives the following bounds. The middle rank is for the ordinary trace at one pole.
$$
\begin{array}{c|rrr}
 u&\dim H^3(V)\text{ at most}&\text{rank at least}&
      \dim H^3(U)\text{ at most}\\ \hline
 3&5559&5550&9\\
 4&2224&2219&5\\
 5&782&782&0\\
 6&282&228&54\\
 7&73&32&41\\
 8&8&1&7
\end{array}
$$

For the joint calculation write $D_j^{(i)}$ for the coefficient of $\gamma^i$ in the degree-$j$ gauge columns. Its output degree is $j-3i$. The [binary recursion](mixed-anchor.md#normalization-and-the-binary-anchor) adds $(s+1)W_{s+1}^{(i-1)}$ to the bracket at $z^s$ for every $i\ge1$. With $x_0=x$ a kernel row in degree $n$, solve successively for the coefficient $x_e$ acting in degree $n+3e$ by
$$
      x_e (D_{n+3e}^{(0)})^{\mathsf T}
       =-\sum_{i=1}^e x_{e-i}(D_{n+3e}^{(i)})^{\mathsf T}.
$$
As in the [first transition](mixed-rotation.md#lifting-the-kernel-rows) each row is solved over the localization at $I$ and has normalized weight $v-2e$. The products are regular at $d=0$ on the overlap after multiplication by $\Delta^7$. In a product advancing from $u$ to $u'$ sum all orders $e_i$ with $\sum_i e_i=u-u'$. The increase of $N$ by $2(u-u')$ compensates the weight loss, so all parts of the lifted row are tested together by the same $J$ coefficient. The calculation checks every degree and parity used for the reduced power trace.

The unordered residues of the three jet degrees modulo three are unchanged. For $5\le u\le8$ the three blocks give
$$
\begin{array}{c|rr}
 \text{residues} & \text{support columns}& \text{rank at least}\\ \hline
 (0,0,1)&316&291\\
 (0,2,2)&352&343\\
 (1,1,2)&523&511
\end{array}
$$
All trace ranks here are lower bounds from integer matrices reduced modulo $1000003$. Denominators are cleared together at all orders of a given row. The combined lower bound is $1145$, equal to the entire overlap bound $782+282+73+8$. This proves the vanishing at count three in the quotient through these four poles. In particular the $102$ possible single-pole classes at orders six through eight cannot remain as classes of the coupled quotient.

Run `python3 -IB mixed-rotation-source.py | cmp - mixed-rotation-source.log` with Python FLINT.
