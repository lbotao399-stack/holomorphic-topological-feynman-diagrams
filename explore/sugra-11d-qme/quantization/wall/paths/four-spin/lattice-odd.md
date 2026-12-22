# One vector in sheaf degree one

Use the [first-jet lattice](lattice.md) at determinant nine and raw gauge degree seventeen. Write $M=H^1(\mathcal H^{17})$ with the twist there, taking all spatial weights together. Let $L_m$ be the divergence-free fields of Taylor order $m$. Put
$$
 K_2=\ker(\Lambda^2 L_2\longrightarrow L_3),\qquad
 K_3=\ker(\Lambda^3 L_2\longrightarrow L_3\otimes L_2),
$$
where the second map takes the cyclic sum of $[X,Y]\otimes Z$. Suppose a linear-equivariant quadratic restriction $F:L_2\to M$ at the stated weight satisfies
$$
           \left.(\mathcal L_X F(Y)-\mathcal L_Y F(X))\right|_{K_2}=0 .
                                                                     \tag{1}
$$
Here $\mathcal L$ is point transport. Then $F(X)=\mathcal L_X T$ for a linear-equivariant scalar $T\in M$. The assertion includes arbitrary derivatives of both currents.

## The only additional relation

The [principal-parts calculation](lattice.md#from-the-open-calculation-to-principal-parts) is unchanged. Filter by current count and work at the first count of $F$. Use $s,r$ for the numbers of positive-derivative currents of kinds $D,C_4$, respectively, $n=s+r$ and $q'=17-2s-4r$ for the remaining degree. The latter contains the constant currents and open words. It is odd, so at least one open exterior word has length three or five. Its contribution lies in at least three rows and the first row of the remaining shape $\lambda$ is at most $(q'-1)/2$.

For $n<5$ with either one or two quadratic arguments the first $5-n$ rows before the horizontal momentum strips must supply at least $9(5-n)-4$ entries, by [the two-quadratic table](pairs.md). They have at most $q'+s+3r=17-n$. Thus $n\ge3$, and equality at three is impossible since the first two rows omit a box of the odd word. In particular $q'\le9$.

Apply the [same rational matrices](lattice.py) to the [odd weights](lattice-odd.py). The [replay](lattice-odd.log) gives
$$
\begin{array}{c|r|r|r|r}
 q'&\text{word multiplicity}&\text{dual coordinates}
                 &\text{graded rank}&\text{full rank}\\\hline
 3&3&45&12&12\\
 5&21&297&120&120\\
 7&78&1032&528&528\\
 9&337&4115&2567&2570 .
\end{array}
$$
The difference occurs solely at $\lambda=(2,2,2,2,1)$ with four positive two-form currents. This shape cannot occur on one quadratic since the first row before the four momentum strips has length at most $2+4+2=8$ including the quadratic. On the double equation it must be tested.

Lift $F$ equivariantly at its first count to the comparison with only open joins and the full old current tensor. Call the lift $F_0$ and set
$$
       G(X,Y)=\left.(\mathcal L_X F_0(Y)-\mathcal L_Y F_0(X))\right|_{K_2}.
$$
By (1) the result lies in the additional relation just identified. Each contraction of an element of $K_3$ by a linear functional on one argument belongs to $K_2$. The commutator identity therefore gives
$$
      \left.\big(\mathcal L_XG(Y,Z)+\mathcal L_YG(Z,X)+
                      \mathcal L_ZG(X,Y)\big)\right|_{K_3}=0 .      \tag{2}
$$
Polarize, fix four positive two-form slots and evaluate all other currents at constant jets. Project (2) onto momentum degree at least two in each selected potential. As in [the scalar calculation](lattice.md#the-one-quadratic-equation) no other choice of four positive slots survives this projection. The remaining constant current and open labels transform just linearly and we may project to each copy of $\lambda$ separately.

## Four momenta and two quadratic fields

Extend $G$ from $K_2$ to the whole alternating square by a linear-group projection. Equation (2) is independent of this choice. The complementary weight to $\lambda$ is $(8,7,7,7,7)$. Use determinant exponent seven and one auxiliary vector $v$. Write $p_h,\varepsilon_h$ for the momentum and potential of current $h$, represented by $p_h\wedge\varepsilon_h$, with $1\le h\le4$. Complete the four independent momentum rows to a matrix $B$ by adding a fifth row, locally kept fixed. Its symbol is $(\det B)^7$ times the array at the identity on
$$
             Bv,\qquad B^{-\mathsf T}\varepsilon_h,\qquad
             BY(B^{-1}z),\quad BZ(B^{-1}z).
$$
At this frame each potential can be tested on a single basis covector other than its own row. Use the [quadratic basis](../vectors/#coordinates-on-five-momenta) doubled to clear halves. Define the fifth charge of a field to be its fifth lower count minus its fifth output count. The two charges plus the number of fifth potentials minus the fifth component count of $v$ must equal seven. Thus at most one potential is horizontal, meaning in the first four directions.

The $550$ alternating coordinates consist of $6(4+1+12\cdot4)$ on pairs of the four fields of charge two, and $4\cdot16\cdot4$ on charge two paired with charge one. This allows arbitrary ordered potentials before their final permutation projection. The bracket image on these coordinates has dimension sixteen. Indeed a nonzero bracket here has charge three. In dual coordinates $z^i,e_i$ this leaves the four cubic fields $(z^5)^3 e_i$ for horizontal $i$, with four horizontal choices of $v$.

For the test use triples with at most one horizontal potential, satisfying the same fifth-charge rule with three fields. At least three of the six lower field indices are fifth indices. Thus any horizontal label occurs at most four times among all the potential and lower field indices. Independent row scalings at the frame show that the tested degree in every momentum is at least $7-4=3$. The projection onto degrees at least two in (2) loses none of these equations.

Let $R_{ij}$ act on the frame inputs as the matrix unit sending vector label $j$ to $i$, changing covector label $i$ to $j$ with a minus sign, including the two fixed quadratic arguments and the determinant term $7\delta^i{}_j$. Write $\mathbf 1_{i\le4}$ for the indicator of a horizontal output. For $X=z^j z^k e_i$ the [one-form derivative rule](../eleven-cycle/#five-independent-momenta) on the four rows is
$$
 \mathbf 1_{i\le4}
       (R_{ij}R_{ik}-\delta^j{}_i R_{ik})
 +\sum_{\substack{1\le h\le4\\\varepsilon_h=e^i}}
 \left( R_{hk}\big|_{\varepsilon_h=e^j}
             +R_{hj}\big|_{\varepsilon_h=e^k}\right) .
$$
Replace the indicated potential before applying the operator. Delay the gradient relations until final evaluation. The common Lie-action sign drops out of (2).

The [rational calculation](lattice-triples.py) tests $8960$ commuting placements, of rank $470$. It then takes dependencies among the alternating bracket columns at total fifth charge three. The first $560$ further kernel triples raise the rank to $534$. In every row the sixteen bracket images are annihilated exactly. Since $550-534=16$, the entire kernel consists of bracket images. This proves $G=0$ on $K_2$ at the identity frame and hence everywhere by covariance and polynomiality.

## The full current tensor

By [quadratic presentation](quadratic-presentation.md), $F_0$ now extends to an equivariant one-cocycle on all nonlinear fields. Extend it by zero on traceless linear fields. This gives the point cohomology problem with separated currents and a passive spatial factor. Use $s,r$ now for **all** two- and four-form currents, including constants. Put $q=17-2s-4r$. The open factor is a linear subquotient of exterior words of total size $q$ and width at most $(q-1)/2$. In particular $q\ge3$ and $s+r\ge4$ on the one-quadratic support. A missing quadratic restriction already implies vanishing by generation.

* For $r=0$ apply the [rank-four contraction](../marked-scaling.md#point-assertion) at exponent nine. The width is at most four, so the base weight at $v$ vertical ghosts and $b$ vertical exterior indices is $90+10v-10b>0$.
* For $r=1$ use [one spectator](../marked-four-form.md#one-spectator) at exponent nine. There are at most three open columns. In the stabilizer frame $b=9+v$ vertical entries are required on the four-form, its derivatives and the passive factor together. At one linear or quadratic generator at least $46-17-2-10=17$ horizontal derivatives fall on the one four-form. At zero ghosts the bound is $45-17-9=19$. No two of these symmetric derivatives can pair together in a symplectic invariant. The open columns, four-form and generator supply at most $3+1+3=7$ partners. Both degree zero and degree one therefore vanish by the stabilizer argument.
* At $r\ge2$ and $s+r=4$ the open width is at most two. Adding the four potential columns and both lower indices of one quadratic gives width at most eight before the four momentum strips, too small. For $s+r\ge5$, the inequality $q\ge3$ leaves only $(s,r,q)=(3,2,3)$. Write each four-form as the volume contraction by an unrestricted divergence-free vector. This leaves determinant exponent seven, three two-form potentials and one passive exterior triple. Use the [single active row](../coupled-nine/three.md#extension-and-lower-restrictions) at these five momenta with one of the unrestricted vectors active. Explicitly, its fifth weight $d$ before inserting the quadratic is between $7-3-1=3$ and $7+1=8$, the latter allowing the other vector output. The active momentum order is at least $d-2\ge1$. The [single-insertion rank](../coupled-nine/single.cpp) in this range has four incoming rows and joint rank $920$ with the cubic bracket coordinates. The [ordered frame argument](../seven-transport/#ordered-five-momentum-calculation) gives a scalar primitive. The three potentials and exterior triple cost at most four inverse determinants by complementary minors. Thus this primitive is polynomial, with the gradient conditions retained and the current permutations restored by averaging.

All restrictions to the rank-four locus used here are injective in cohomological degree one by the codimension-three support argument in the cited proofs. The scalar primitive can be projected to the specified grading and equivariance by complete reducibility. Project its image to the current-graded term, lift equivariantly to the filtered module and subtract the actual Lie derivative of this lift. This raises the first current count, and the filtration is finite. Thus (1) is exact on the full sheaf-degree-one term.

Run
~~~sh
python3 -IB lattice-odd.py | cmp - lattice-odd.log
python3 -IB lattice-triples.py | cmp - lattice-triples.log
~~~
