# Relative degree two

Take the [quadratic symbol](../#relative-symbols) with the two potential polarizations equal to $u$. Its momentum $k$ enters through the square of the decomposable two-form $k\wedge u$ on the five-dimensional tangent space $V$. Write $W=\ker k\cap\ker u$ for a three-plane. Independent $k,u$ suffice by polynomiality. The [transport formula](../four/lift.md#relative-degrees-two-and-one) splits the degree-two bracket from the marked-vector bracket. Here $b$ denotes the strict bracket on the vector slots. In slot $i$ the momentum $q_i$ and polarization $X_i$ satisfy $q_i(X_i)=0$, and $a_i\ge1$ is the momentum order minus one. The total excess is sixteen.

The [joint three-plane calculation](planes/) proves that every closed eight-slot symbol restricts to a boundary on $W$. Its dimension identity is $155542=32166+123376$. The [full calculation](normal/) gives $2972197=359727+2612470$ on all polarizations. The following independent calculation detects the last sixteen coordinates of the three-plane restriction.

## Detection on a three-plane

Restrict all $X_i$ to $W$. Use an ordered basis $(e_i)^a$ with dual $(e^i)_a$ such that $k=e^4,u=e^5$. In the following test a mark means a nonzero third component. At eight slots the space of restrictions vanishing on tests with at most two marks has dimension **sixteen**. The outgoing bracket is injective on it. Hence for a closed coefficient on this three-plane two marks suffice, even though they do not detect arbitrary coefficients.

The restriction is a complex since the vector bracket has polarization in the span of its two inputs. It cannot increase the number of marks from a test to a fused test. The same reasoning applies to restriction to any two-plane in $W$. The action preserving $W$ varies the two-plane, so the condition at eight slots is vanishing whenever six polarizations belong to one two-plane in $W$.

The [full restriction character](threechar.md) gives $35715,155542,358691$ at seven, eight and nine slots. Thus the projection at eight slots to at most two marks has dimension $155542-16=155526$.

### The alternating determinant

At fixed momenta, a transverse polarization in $W$ varies in a two-dimensional space. Test the $2^8$ multilinear coefficients by requiring six polarizations to be in a common plane. In coordinates write $q_i|_W=(x_i,y_i,1)$ and take $(1,0,-x_i),(0,1,-y_i)$ as transverse basis. For a plane normal $(s,t,u')$ the two coefficients of the constrained vector are
$$
                   (t-y_i u',\ x_i u'-s).
$$
The two unconstrained slots are arbitrary. The [integer test](three-plane.py) gives $255$ independent rows out of $448$ modulo $251$. Lifting the entries as integers gives rank at least $255$ over the function field of the momenta.

For the missing direction take the trace-free endomorphism $(B_i)^a{}_b=X_i^a(q_i|_W)_b$ of $W$. Take the determinant of the eight rows of coordinates of $B_i$, listing entries by column and then row and omitting the last diagonal entry. Denote it by $\Delta$. With six polarizations in one plane those six matrices lie in the trace-free part of the maps into that plane, of dimension $2\cdot3-1=5$. Thus $\Delta$ vanishes. It is the restriction of a full tensor up to the following explicit factor:
$$
 \operatorname{Alt}\big[
   \operatorname{tr}(B_0 B_1 B_2)
   \operatorname{tr}(B_3 B_4 B_5 B_6 B_7)\big]=-360\Delta .
$$
Alternation sums all signed permutations without division. Both sides are alternating forms on the eight-dimensional traceless algebra. Evaluation on the [coordinate basis](three-plane.py) gives the displayed integer. On $V$ take $X_i^a(q_i)_b$ in the two traces. Their restrictions are precisely the traces on $W$, by cyclic contraction.

### Polynomial divisibility

The determinant is nonzero over the generic momenta and remains nonzero as a multilinear form at the generic point of every divisor in momentum space. To see this, for each slot consider the space
$$
        \{X\otimes(q_i|_W): X\in W,\ q_i(X)=0\}.
$$
For every subset of slots the sum of these spaces has dimension at least the size of the subset. In codimension one no projected covector vanishes, no two are proportional and at most one triple is dependent. Indeed the distinct triple determinants are nonassociate irreducibles. One or two slots therefore give dimensions two or four. A triple gives at least four. Any four through six slots contain an independent triple giving dimension six. In seven or eight slots there are four projective points with every triple independent. An endomorphism orthogonal to the corresponding spaces under the trace pairing has these four covectors as left eigenvectors. The first three diagonalize it and the fourth forces a scalar. Thus the sum has dimension eight.

For completeness, the dimension inequalities allow a choice of independent representatives. If a proper nonempty subset attains equality, first solve on it and then in the quotient by its span. Otherwise take a nonzero element of one space and pass to its quotient. Induction proves the claim.

Consequently the previous rank $255$ is exact and every symbol under consideration restricts to $\Delta$ times a rational function of the momenta. At each divisor take local transverse bases, possible since the projected covectors do not vanish there generically. A coefficient of $\Delta$ is a unit by the preceding argument. The rational function is therefore regular at every divisor, hence polynomial.

### Counting the polynomial factors

On a fixed list of excesses the factor has multidegree $(a_i)$ and is symmetric on the slots of each equal excess. Under $q_i\mapsto q_i g$, $X_i\mapsto g^{-1}X_i$ with $g$ preserving $W$, write $A,C$ for the induced endomorphisms of $W,V/W$. The determinant is invariant. The symbol has determinant weight four, with $(k\wedge u)^2$ contributing $(\det C)^2$ when the two covectors move. With them fixed the factor transforms by
$$
                   (\det A)^4(\det C)^2.
$$
In particular it is invariant under upper unitriangular changes. Thus one counts highest weight $(4,4,4,2,2)$ in the tensor product of $\operatorname{Sym}^{m_j}(\operatorname{Sym}^j V)$ over distinct excesses $j$ of multiplicity $m_j$. No $j>4$ occurs by the horizontal-strip rule applied before symmetrizing equal slots.

The [character test](three-plane.py) multiplies the weight series for the symmetric powers with integer coefficients. In the Weyl alternation it reads the coefficients at $(8,7,6,3,2)$ minus each permutation of $(4,3,2,1,0)$, with the permutation sign. The latter has the same sign as a permutation of the increasing list since reversal in five positions is even.

| Excesses | 11111344 | 11112244 | 11112334 | 11113333 | 11122234 | 11122333 | 11222224 | 11222233 | 12222223 | 22222222 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Multiplicity | 0 | 1 | 1 | 0 | 2 | 2 | 2 | 5 | 2 | 1 |

### Outgoing bracket

The [sixteen columns](three-plane.py) multiply the alternating trace by the product of two five-momentum determinants and two three-momentum determinants on $W$. Each three-momentum determinant lifts by contracting the momenta with $(k\wedge u)^\sharp$ for the inverse volume. In the script a mask selects the momenta in increasing order of its set bits, starting at zero. Sum the product over permutations within each equal-excess block. On other orderings transport this scalar factor symmetrically, keeping the trace alternating.

For a nine-slot test use three marks and put the fused slot first. In positions $i<j$, numbered from zero, substitute
$$
 q=zq_i+q_j,\qquad
 X=q_j(X_i)X_j-zq_i(X_j)X_i .
$$
Use sign $(-1)^{i+j}$ and take the coefficient of $z^{a_i+1}$. The fused excess is $a_i+a_j$. Each momentum determinant is at most linear in $z$ and the trace contributes at most two further powers. Interpolation at the integers zero through six is exact. The remaining slots keep their order in the alternating determinant. Only the symmetric factor is evaluated on the sorted list.

For the [sixteen tests](three-plane.log) the determinant with $\Delta$ is $13$ modulo $17$ and $72$ modulo $251$. With the full alternating traces these residues are $13$ and $167$. Thus the dimension bound is attained and the outgoing map is injective. In particular these sixteen conditions may be added to the outgoing ranks tested at zero, one and two marks in $W$. No claim on arbitrary five-dimensional polarizations follows from the three-plane calculation alone.

The [independent test](checkplanes.py) uses $q_i|_W=(i,i^3,1)$, $1\le i\le8$, and all coefficients in the plane normal. Its [rank](checkplanes.log) is $255$ on $3136$ rows. [Direct polynomial multiplication](checkthree.py) gives the same [determinant residues](checkthree.log) without interpolation.

Run with Python FLINT and a C++20 compiler supporting signed 128-bit integers.

~~~sh
out="$(mktemp -d)"
c++ -std=c++20 -O3 -ftrapv threechar.cpp -o "$out/threechar"
"$out/threechar" | cmp - threechar.log
for test in three-plane checkplanes checkthree
do
    python3 -IB "$test.py" | cmp - "$test.log"
done
rm "$out/threechar"
rmdir "$out"
~~~
