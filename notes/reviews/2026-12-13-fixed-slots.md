# Independent check of the six common current slots

[Fixed graph theorem](../../explore/circuit-general/bulk3-angular/wagner/fixed_slots.md) · [Cut enumeration and rational inversion](2026-12-13-fixed-slots.py) · [Receipt](2026-12-13-fixed-slots.json) · [Termwise placement checks](2026-12-13-fixed-slots.partition.json)

For the specified twenty graphs there is **exactly one** choice of six common slots permitting graphwise pointwise recovery for every rational nonsingular frame. In the historical zero-based numbering it is
$$
  8,\ 10,\ 12,\ 13,\ 14,\ 15 .
$$
This statement concerns recovery by an identity in the original currents, with resistance-independent coefficients. The impossibility result below allows arbitrary actual positive resistances. It does not exclude identities satisfied only after integration.

## Source-side cuts

I enumerated sets on the vertex side on all 341 graphs in the four families, using the [original sixteen edges](../../explore/circuit-general/fiveloop/enum_d3.json). For each site $s=8,9,10$ take all 256 sets consisting of $s$ together with a subset of sites 0 through 7. Form the bit mask of edges crossing each set by adding the incident-edge masks of its vertices modulo two. This step only finds cuts. The recovery coefficients themselves have ordinary signed integer values. For every cut of size at most the slot budget, mark all slot sets of that budget containing it. Intersect the three lists of marks.

Membership is equivalent to separation of all four sources. A cut about one source contained in the allowed slots prevents paths from that source to the other three through the remaining edges. Conversely the connected component containing just that one source supplies one of the enumerated cuts. Thus the intersection needs only the first three sources. For the independent check of all eighty archived signed rows I also enumerated the cuts about site 11. For the displayed twenty graphs every signed row in [the original receipt](../../explore/circuit-general/bulk3-angular/wagner/fixed_slots.json) occurs in the corresponding list.

| Family | Number of historical graphs | Graphs working with the displayed six slots | Five-slot sets working on at least five graphs | Six-slot sets working on at least five graphs |
|---|---:|---:|---:|---:|
| V8_1 | 136 | 13 | 15 | 403 |
| V8_2 | 74 | 9 | 2 | 182 |
| V8_3 | 38 | 11 | 3 | 90 |
| V8_4 | 93 | 14 | 12 | 285 |

Across the 4,368 five-slot sets, the maximum of the smaller number of working graphs in the last two families is four. Across the 8,008 six-slot sets, 67 work on at least five graphs of both last families, and 17 work on at least five graphs of all four families. These counts use the separation criterion alone. Restricting to the twenty specified witnesses and requiring every graph to work leaves the unique set above.

## Necessity for any prescribed nonempty list

Suppose a selected graph has an unseparated pair. Even when the nonempty direction list is prescribed in advance, one can send its first direction to a dipole on that pair by a nonsingular rational source frame. Extend the first direction to a rational basis and the dipole to a basis of balanced injections, and take the isomorphism between the two bases. Give allowed edges resistance $T\ge1$ and the others resistance one.

An Ohmic flow minimizes energy. Subtracting it from any other feasible flow gives a divergence-free difference. The energy cross term vanishes by moving the incidence matrix from the potential gradient to that difference. On the dipole there is a unit flow on a complementary simple path of at most eleven edges, giving energy at most eleven. Thus every selected current in that direction has magnitude at most $\sqrt{11/T}$. In each other fixed direction an arbitrary feasible tree flow of unweighted squared norm $C$ has energy at most $CT$, so each selected current has magnitude at most $\sqrt C$. All the allowed words tend to zero. No fixed rational linear combination can equal one. This necessity also applies to graphwise formulas using an arbitrary finite collection of such words with the dipole direction present in each.

## Recovery and matrix checks

The signed cut current for a source is its injection by conservation, with the sign of an edge being the indicator of its first endpoint minus that of its second endpoint. A nonzero direction has a nonzero injection on at least one of the first three sites in an invertible frame. Dividing the corresponding signed sum by that injection gives one independently of resistances. Multiply these identities over the positions, or use the empty product at length zero. The coefficients reading the three sources from the currents are already fixed before choosing the frame.

For the bare rows I used the independent [path channels](2026-12-13-path-bare.json) and [two further families](2026-12-13-more-bare.json). For indices 320, 325, 326, 327, 328 I added the separate two-point and plane channels in the Wagner receipts and checked against their totals. The review performs exact rational row operations on each of the four five-by-five matrices with columns
$$
  1,\ \zeta(3),\ \zeta(5),\ \zeta(3)^2,\ \zeta(7).
$$
All four determinants are negative. Both the determinants and the full inverses agree with the original receipt. Applying an inverse to the recovered column after division by the common fifth power of the source determinant gives all five displayed numbers. This proves an inclusion of spans without assuming independence of any period constants. It also does not impose a five-generator upper bound on arbitrary individual Wagner words.

## Termwise placement on the eleven-edge chart

I also checked [the selector](../../explore/circuit-general/bulk3-angular/wagner/partition.py) on [327](../../explore/circuit-general/bulk3-angular/wagner/327.json) and [328](../../explore/circuit-general/bulk3-angular/wagner/328.json). Complete each of the six finite vertices to incident power 16 using a seventh point at infinity. Since the finite powers sum to 40, the total at infinity is $6\cdot16-2\cdot40=16$. The two charts use complementary triples, each with a linked pair and a spectator in its integrated triple. The sum of the two pair charges at infinity is therefore 16 minus the two spectator powers. The strict pair tests make these spectator powers at most seven each, so the sum is at least two. Both pair charges cannot be negative. This suffices for the placement choice. It does not on its own imply that every later divergence solve will succeed.

The optional replay computes the completed powers from the raw eleven entries before comparing with any returned placement. It checks the scalar integer weight times the product of $\Gamma(p_e)$ on the finite edges, every incident sum and all 112 cuts of sizes two through five. Switching which triple of the six vertices supplies the finite anchors keeps the original position integral and this coefficient unchanged. The normalization uses the same translation and radial quotient on both charts as in [the original position integral](../../explore/circuit-general/bulk3-angular/wagner/README.md#position-integral-and-four-anchors). The replay matches every allocated tuple to an eligible chart, including the anchor-to-anchor powers.

| Index | Terms | Forced first | Forced second | Either | Strict cut tests |
|---|---:|---:|---:|---:|---:|
| 327 | 9,653 | 476 | 108 | 9,069 | 1,081,136 |
| 328 | 2,923 | 56 | 56 | 2,811 | 327,376 |

The minimum pair-charge sum is three on both tables. The minimum strict cut margin is one. Every selected spectator has positive powers. This checks the selection and original normalization, without redoing the later period elimination.

## Replay

The first command only needs Python and the saved receipts. The optional second calculation uses the two original scalar checkpoints, which can be generated with the Wagner script.

~~~sh
python3 -B notes/reviews/2026-12-13-fixed-slots.py | cmp - notes/reviews/2026-12-13-fixed-slots.json
python3 -B explore/circuit-general/bulk3-angular/wagner/scalar.py /tmp/fixed-slot-scalars 327 328
python3 -B notes/reviews/2026-12-13-fixed-slots.py --partition /tmp/fixed-slot-scalars | cmp - notes/reviews/2026-12-13-fixed-slots.partition.json
~~~
