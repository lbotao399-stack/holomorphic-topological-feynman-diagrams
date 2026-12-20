# The seven-input differential at principal weight thirty-five

In the simultaneous differentiated complex $S$ the map
$$
 Q:S^7_{35}\longrightarrow S^8_{35}
$$
has rank $23$. Thus $H^{12}(E(5|10),\mathfrak{sl}_5)_{25}=0$ by the [relative comparison](STRONG.md). The upper bound $23$ is the seven-slot Laurent endpoint, since the ordinary fixed-length puncture at $d=12,m=7$ vanishes by the same calculation with $\ell=1$. Indeed $D=1-n-j$ there, impossible for $n\ge2$, with no $r=0,1$ solution in the remaining cases. The positive-length orbit bound is $26+1-7+12-12+3=23$ by the [Laurent calculation](../third-order/uniqueness/weight25/). The [endpoint calculation](endpoint.md) gives the same dimension by the ordered product.

The lower bound uses 22 seeds with one form and one seed with seven forms. Use the source unit coupling. Number seven seed slots from zero through six, and use the volume determinants of the ordered covectors. For a mask $A$ write $p_A$ for the list of $p_i$ in increasing order of its set bits. A vector wave is transverse with polarization $u_i$, and a potential wave with polarization $\alpha_i$ gives the form $p_i\wedge\alpha_i$.

For one form in position six the seed specified by $A,B,C,f_0,\ldots,f_5$ is the full alternation on its six vector inputs of
$$
 \det(p_A)\det(p_B)\det(p_C,p_6,\alpha_6)
 \prod_{\substack{0\le i\le5\\\mathrm{vector\ slots}}} p_{f_i}(u_i).
$$
For the seven-form seed use the full symmetric sum of
$$
 \det(p_0,\alpha_0,p_1,\alpha_1,p_4)
 \prod_{\substack{2\le i\le6\\\mathrm{remaining\ form\ slots}}}
 \det(p_{A_i},\alpha_i),
 \qquad (A_2,A_3,A_4,A_5,A_6)=(23,89,116,101,78).
$$
Each mask $A_i$ contains $i$. Every seed has at least two powers of each momentum, including the one extracted in each form. Its total momentum degree is 20 or 23, respectively, giving principal weight 25 in both cases. The program checks the masks and cutoffs.

Apply the ordered product of all ten constant-form operators for the coordinate two-forms in lexicographic order. On conserving symbols these operators anticommute and square to zero. Each increases principal weight by one and preserves the positive cutoffs. The product is invariant since the determinant of the two-form representation on $SL_5$ is one. Consequently its image is in $S^7_{35}$.

Test the differential on seven vectors and one form with label seven. Move each fused pair to the front, leaving the other slots in order. With $0\le i<j\le6$ the vector at the summed momentum has polarization
$$
 (-1)^{i+j-1}\big(p_i(u_j)u_i-p_j(u_i)u_j\big).
$$
With vector $i$ and the final form, the new potential has polarization
$$
 (-1)^i\big(\alpha_7(u_i)p_7-p_7(u_i)\alpha_7\big).
$$
The first expression is minus the vector commutator and the second is minus contraction into the field strength, each with its unshuffle sign. These are the full plane-wave formulas before integrating by parts. On the resulting seven slots apply the ten operators on tests in lexicographic order. Each action on a slot with momentum $p$ sends $u$ to $-\iota_u f$ as a potential, or $\alpha$ to $(f\wedge p\wedge\alpha)^\sharp$ as a vector, with the sign from preceding vector slots. Discarding states that cannot reach the prescribed form count with the remaining actions leaves exactly the required sum. Expanding a transverse combination into coordinate directions is used only for multilinear evaluation.

In [the certificate](seven.txt) the first 23 lines contain the eight ordered five-component momenta, followed by seven vector basis labels and one potential basis label increased by five. The next 22 lines are the one-form seeds and the final line is the extra momentum label of the first determinant in the seven-form seed followed by its five masks. The replay uses the full signed polarization, with no multiplicity division. Intermediate determinants on entries bounded in absolute value by twenty have magnitude at most $5!\,20^5<2^{31}$. In one operator step an output has at most $7\cdot25$ incoming elementary contributions, each of magnitude at most $256\cdot20$. The contraction recursion and elimination reduce after each step. The displayed minor has determinant $155$ modulo $251$, hence full rational rank. Reversing the ten operators has sign $(-1)^{45}=-1$, so all 23 pivots reverse, giving $96$ modulo $251$. [A second prime](seven-controls.log) gives $177$ modulo $257$.

```sh
c++ -std=c++17 -O3 seven.cpp -o /tmp/strict-seven
/tmp/strict-seven < seven.txt | cmp - seven.log
( /tmp/strict-seven reverse < seven.txt && /tmp/strict-seven 257 < seven.txt ) | cmp - seven-controls.log
```

Independent AI calculation by Codex `bulk_four`.
