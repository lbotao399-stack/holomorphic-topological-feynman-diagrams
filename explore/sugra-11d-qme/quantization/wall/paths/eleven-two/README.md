# Four vectors with two closed currents at determinant order eleven

In the [two-copy comparison](../higher/cycles.md) with total degree twenty-seven, four vectors and two two-form currents, the first factor is the free [degree-nineteen module](../nineteen.md). Move its translations onto the other arguments. This gives the [point transport complex](../eleven-cycle/#transport-with-a-current) for divergence-free vector fields vanishing at the origin. Its coefficient tensor is
$$
               (\det E)^3\otimes\operatorname{Sym}^2(\Lambda^2 E)
$$
on the space $E$ of first jets. Quadratic fields act trivially on this tensor and by Lie derivatives on the currents. We prove vanishing in vector degree four.

## Two quadratic insertions

Write $C$ for an invariant closed four-cochain. With two linear insertions the width before the two remaining vector and two current derivative strips is at most $5+2+2=9$. This cannot reach the fifth row of length eleven. By invariance and Cartan's identity the contraction by a bracket of linear fields is zero, hence so is every linear contraction since $\mathfrak{sl}_5$ is perfect.

Polarize the two remaining vector arguments by $u_i(e^{p_i(z)}-1)$ for $i=1,2$, $p_i(u_i)=0$. Polarize the closed currents as exterior derivatives of $\varepsilon_i e^{p_i(z)}$ for $i=3,4$, with covectors $\varepsilon_i$ modulo $p_i$. Test the symmetric square by two alternating forms $D,D'$ symmetrically. These symbols separate the jets by the [incidence and gradient equations](../eleven-cycle/#five-independent-momenta). On the dense set of independent momenta choose coordinates with $p_i=e^i$. Here $(e^i)_a$ is the basis dual to $(e_i)^a$ for labels $1,\ldots,5$, and $z^i=(e^i)_a z^a$.

The required determinant power after removing the cube is eight. Count fifth components. Each of $D,D'$ supplies at most one fifth covector, the two potentials at most two more, and the two inserted quadratics at most four. Equality forces all eight and forbids every fifth vector component. Thus it suffices to test
$$
 \begin{gathered}
       X_i=(z^5)^2e_i,\qquad 1\le i\le4,\qquad
       \varepsilon_3=\varepsilon_4=e^5,\\
        D=e^l\wedge e^5,\qquad D'=e^m\wedge e^5,
                    \qquad l,m\le4
 \end{gathered}
$$
with horizontal $u_1,u_2$, meaning their fifth components vanish. Indeed the quadratic test uses only the coefficients of $(z^5)^2$ in horizontal output directions, which are unrestricted by divergence. Write $G_{jk}=\iota_{X_k}\iota_{X_j}C$, and $G_{jk}(l,m)$ for these values with the horizontal polarizations fixed.

The $X_i$ commute. Inserting three of them into $C$ gives zero as a cochain since their common covector supplies only one horizontal strip, in addition to the remaining vector and two current strips. The width before these four strips is at most seven. Cartan's identity therefore gives, for distinct $i,j,k\le4$,
$$
      \mathcal L_{X_i}G_{jk}+\mathcal L_{X_j}G_{ki}
                            +\mathcal L_{X_k}G_{ij}=0.             \tag{1}
$$

For (1) vary the potential covectors and alternating forms at the coordinate frame, keeping both vector polarizations horizontal. Write $R_i$ for the derivation on the input tensors replacing $e^i$ by $-e^5$ in $D,D',\varepsilon_3,\varepsilon_4$. Indeed changing $p_i$ by $t e^5$ is a determinant-one shear. It fixes the horizontal vectors and the $X_j$, acting on covectors by the inverse transpose. The bracket and one-form Lie derivative give the following action up to a common sign,
$$
 R_i^2+\ 2\sum_{\substack{r\in\{3,4\}\\\text{potential slots}}}
       \varepsilon_r(e_i)\,R_r\big|_{\varepsilon_r=e^5}.            \tag{2}
$$
The notation means first substitute the displayed covector in slot $r$, then apply the derivation, keeping the outside coefficient unchanged. The first term comes from $(z^5)^2\partial_i$ on the exponentials. The vector correction vanishes on horizontal polarizations, and the second term uses $d(z^5)^2=2z^5 e^5$ on a potential.

* If $i=1$ or $2$ is absent from $\{j,k\}$, set $\varepsilon_3=\varepsilon_4=e^i$, with $D,D'$ as above. The $X_j,X_k$ terms vanish by the fifth-component count. In the $X_i$ term only the two replacements of the potentials contribute, giving $2G_{jk}(l,m)=0$.
* Only $G_{12}$ remains. Use $i=3$ in (1), both potentials $e^5$ and $D=D'=e^3\wedge e^4$. Formula (2) gives $2G_{12}(4,4)=0$. Using $i=4$ gives $2G_{12}(3,3)=0$.
* Put $i=3$, $\varepsilon_3=e^5$, $\varepsilon_4=e^3$, $D=e^3\wedge e^l$, $D'=e^m\wedge e^5$, with $l=1,2,4$. The other two actions cannot change $\varepsilon_4$ to $e^5$. The $X_3$ action gives
$$
          -2G_{12}(l,m)-2\delta^4{}_l G_{12}(3,m)=0 .
$$
Here $\delta^4{}_l$ is the coordinate identity. This removes all entries with $l=1,2$, and with $l=4,m=3$ removes the last mixed entry by the preceding diagonal test.

Symmetry in the alternating forms proves $G_{jk}=0$ at this frame. Covariance and density now give vanishing on every pair of divergence-free quadratics.

## Single insertion and its primitive

Put $F(X)=\iota_X C$ for a quadratic $X$. Cartan's identity and the double contraction give
$$
            \mathcal L_X F(Y)-\mathcal L_Y F(X)=0,\qquad [X,Y]=0.    \tag{3}
$$
For an invariant three-cochain $T$, one linear or quadratic insertion leaves four unrestricted strips and width at most $5+2+2=9$, so $\iota_X d_X T=\mathcal L_X T$, with $d_X$ the transport differential. It remains to prove that (3) forces $F(X)=\mathcal L_X T$ for one such $T$. Then $C-d_XT$ is closed and zero on linear and quadratic insertions. It vanishes by [generation](../README.md#the-three-terms-in-total-degree-twenty-one).

Use three vector momenta and two current momenta. Write $B$ for the matrix of these five rows. By [frame covariance](../eleven-cycle/#five-independent-momenta) the symbols on the invertible locus are $(\det B)^8$ times the arrays at the identity frame evaluated on
$$
 Bu_i,\qquad B^{-\mathsf T}\varepsilon_r,\qquad
 B^{-\mathsf T}DB^{-1},\quad B^{-\mathsf T}D'B^{-1},\qquad BY(B^{-1}z).
$$
The last argument occurs only for $F(Y)$. Each exterior pair costs just one inverse determinant by complementary minors. The two potentials cost two more and the quadratic at most two. Thus at least two determinant factors remain and every array for $T$ defines a polynomial positive-jet cochain. The arrays annihilate the forbidden potential direction in each current. By exactness of the polynomial Koszul complex in each of the two independent momenta this amounts to testing closed two-forms. The momentum degrees for $T,F$ are respectively $40+3-2-4=37$ and $36$. Including the generator of weight nineteen and the two potentials' covector labels gives $58$ for $T$ and, including the quadratic, $59$ for $C$, as required.

The arrays alternate in simultaneous permutations of the three vector and coordinate labels and are symmetric for the two current labels. Each polarization has four allowed basis entries. Use the 55 unordered pairs of exterior basis forms and the [70 quadratic basis elements](../vectors/#coordinates-on-five-momenta). The [calculation](check.cpp) uses the vector bracket and both potential terms from the [one-current differentiation rule](../eleven-cycle/#five-independent-momenta) and the 825 termwise commuting quadratic pairs.

The composition of the two maps is zero over the integers on all $4833\cdot825=3987225$ equations. With $4657$ independent rows of the incoming map used as coordinate equations on $F$, the joint rank is $327864$ at both primes. Thus
$$
         \dim F-\operatorname{rank}(T\to F)-\operatorname{rank}(3)
                    =327864-4657-323207=0 .
$$
Here $\operatorname{rank}(3)$ denotes the rank of the tested equations in (3). The nonzero minors give characteristic-zero lower bounds, and the integral composition gives the reverse inequalities. This proves exactness in vector degree four.

Run the [replay script](replay.sh) with a C++17 compiler and compare with the [record](replay.log). The three sparse passes may discard expensive equations. Descending substitution on the retained pivots leaves 2979 and 2977 free coordinates at primes 1009 and 1013, respectively. The last pass evaluates original equations on these coordinates until all pivot. During substitution at most 1000 products of residues at most 1012 are accumulated before reduction. The last pass separately checks a bound of $10^6$ on the absolute coefficient sum of each original equation and reduces the resulting entries before elimination. During elimination at most 1800 further residue products accumulate before reduction. These bounds fit signed 32-bit arithmetic. Integer composition uses 64-bit accumulators.
