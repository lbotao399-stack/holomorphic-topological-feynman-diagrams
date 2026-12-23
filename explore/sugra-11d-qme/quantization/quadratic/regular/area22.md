# The area cocycle for the seventh-order restriction

Use the [planar relative chains](../../../further-twist/coherence/translations/area.md#relative-chains), with monomials $p^i q^{h-i}$ recorded as $(h,i)$. The linear pair in order is $q,p$. We need a rational degree-nine cocycle at weight 22, with both linear slots, whose reduction at 251 is known on **all** monomials. Solving only a modular homogeneous equation would leave the lifting question open.

Let $C$ be the full relative chains at weight 22 and $Z$ the relative chains without translations at weight 24. Use the projection $C_9\to Z_7$ which retains the terms starting with $q,p$ and deletes them. This is the negative of deletion with the bracket coefficient $\{q,p\}=-1$. It is a chain map with degree shift two. Filter by the number of linear slots. Brackets cannot increase it, and bracketing two positive slots past two linear slots contributes the original sign.

The [evaluation](area22.cpp) uses exterior words as columns and invariant linear functionals as rows. In each degree profile the selected words and the functionals pair by an invertible matrix modulo 251. The functionals lift by [the highest-weight construction](../../../further-twist/coherence/translations/area.md#rank-certificates). The rational dimensions are exactly those profile sizes. Thus these are bases over the rationals with all duality denominators prime to 251.

* Take a cycle in $C_9$ by solving the full boundary with fixed free coordinates. Check it again on every target row. The rank on the 9019 columns is 5249.
* Append to the $4281$ by $3534$ boundary $Z_8\to Z_7$ the column of values of the target functionals on the projected cycle. The rank increases from 2266 to 2267. Track the row operations and keep the row zero on the original columns and one on the last. Re-evaluate the resulting positive cocycle on every boundary and on the projected cycle.

Both unaugmented ranks equal the characteristic-zero ranks by [the adjacent ranks and Euler characteristics](../../../further-twist/coherence/translations/area.md#relative-chains). In each matrix a maximal minor is a unit at 251, so choosing integral lifts of the free coordinates and solving on that minor lifts every element of the corresponding kernel. This applies first to the full cycle and then to the left kernel of the positive boundary. The lifted pairing is a unit since it reduces to one. Consequently the pullback of the lifted positive cocycle generates the full degree-nine cohomology. Its modular values suffice for testing a rational linear functional regular at this prime. The normalization of the curvature vertex is unchanged.

The output has one nonzero residue followed by nine pairs $(h,i)$ in exterior order per line. It has [144299 entries on 153 degree profiles](area22.log). Vanishing modulo the prime does not require a value to vanish rationally. The largest unreduced elimination and dot-product sums are bounded by $9020\cdot250^2+250<2^{31}$. The [original evaluator](../../../further-twist/coherence/translations/ranks.cpp) supplies the transvectants and the bracket signs.


```sh
set -eu
out="$(mktemp -d)"
trap 'rm -rf "$out"' EXIT
c++ -std=c++20 -O3 -ftrapv area22.cpp -o "$out/area22"
"$out/area22" "$out/words22.txt" > "$out/area22.log"
cmp "$out/area22.log" area22.log
```
