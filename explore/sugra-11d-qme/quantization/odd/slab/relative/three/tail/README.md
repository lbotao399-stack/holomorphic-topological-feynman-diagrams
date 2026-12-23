# Three or more pairings at relative degree three

Use $g_i=k(v_i)$ for the pairing of a vector polarization $v_i$ with the relative momentum $k$. The [last primary subcomplex](../../pairings.md) admits terms with five marked slots. On five distinct slots take
$$
          g_i g_j(k\wedge u\wedge v)(v_\ell,v_m,v_n)
$$
with the two potential covectors $u,v$. The symbol is unchanged by shifting either potential by $k$. Complete the product by four determinants of wave momenta and by one momentum pairing on each remaining vector. Alternate over all vector assignments at the prescribed orders. An active slot has at least one nonzero pairing with $k,u,v$. The space $H=\ker k\cap\ker u\cap\ker v$ has dimension two for independent covectors.

## Five active slots

Use $k=e^5,u=e^4,v=e^3$ in a dual frame. Choose three of the five active polarizations with only the $k$ pairing nonzero among the three, one with only the $u$ pairing and one with only the $v$ pairing. All others lie in $H$. For each wave impose $q_i(v_i)=0$ by adjusting a horizontal component, where $q_i$ denotes its momentum. This permits rational lifts of the probes modulo seventeen.

Only the five active slots can supply the marked slots. In the [bracket](maps.hpp) an active pair would leave at most four active slots. The other pairs preserve the assignment type, with a fusion involving one active slot contributing its ordinary partner's excess to that active slot in the source. Order the [tests](solve.cpp) by decreasing total marked excess. As in [the degree-five elimination](../../five/low/#finite-field-verification), any retained rows in the kernel of the preceding probes are allowed. The [direct check](project.cpp) uses all assignments, both terms in each bracket and all sixteen nonzero roots for coefficient extraction.

At seven slots the incoming rank is at least $1326$. The five outgoing increments from eight slots give
$$
                4729+6372+5755+3072+1147=21075.
$$

## Six active slots

At eight source slots replace the three ordinary pairings by
$$
               (q_i\wedge q_j\wedge q_\ell)(v_{s_1},v_{s_2},v_{s_3})
$$
on the three unmarked vectors. The three momentum labels can come from any slots. On five-active tests all three ordinary vectors must lie in $H$. The displayed determinant vanishes. This also holds after every bracket, since the fused polarization belongs to the span of its two inputs.

Use nine waves with six active polarizations. Fusing two active slots leaves only five, so at least one horizontal slot must participate. For every such fusion allow one of the six resulting active labels to join the two horizontal slots in the ordinary triple. The other five enter the marked factor. The [six-slot test](exterior.cpp) sums over all six choices including when the fused slot is chosen. Move the ordinary slots first, sorting each list by excess and including the sign of the permutation. Row numbers start at zero. For a fused pair $i<j$ use the sign $(-1)^{i+j}$ and take the coefficient of $z^{1+a_i}$ with excess $a_i$, after replacing $q_i$ by $zq_i$ before fusion.

The [literal comparison](direct.hpp) independently sums over all $36$ pairs and all $\binom83$ choices of ordinary slots and takes the coefficient using all sixteen roots. For eight profiles it checks a nonzero result and its vanishing after making one more vector horizontal. The unrestricted probes used to select trial columns do not enter the rank witness.

The six-slot block has rank $4136$ on $4437$ trial columns. Since these columns vanish in the first block, the two outgoing bounds add. The [transcript](verify.log) and the [middle dimension](../primary.log) give
$$
                 \dim H^8(F_3)\le26537-1326-21075-4136=0.
$$

## Verification

The [trial sizes](trial.py) use the hook character
$$
        s_{(3,1,1)}=h_3(h_1^2-h_2)-h_4 h_1+h_5 ,
$$
where $h_j$ is a symmetric power. The five marked slots use the transpose hook under alternation, again $(3,1,1)$. For the additional three-slot determinant, equal-order ordinary momenta are symmetric because exchange of their vectors already changes the sign. Only the full [primary subtraction](../primary.py) is used for the dimension bound. The trial counts need not be attained.

Run `python3 -IB replay.py` with C++20 and Accelerate or CBLAS. It compares both trial tables and the full transcript. Use `--check` for the two literal comparisons and stage layouts. Panel products use the [same exact arithmetic](../../four/bracket/linear.hpp) as at degree four. In the scalar six-slot evaluator there are at most $3!5!$ terms, each contributing at most $16^4$ before final reduction.
