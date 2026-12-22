# Portable full shifted-curvature proof for fixed physical r=3

Scope: exactly the unchanged pinned common exterior/error box, fixed t=1/3. For every finite strictly positive upper-branch gauge above first entry, C=g^3 xi_gg/(2r)<−1. The strict one-sided limit at the simple first onset is not a positive-source value, and at infinite gauge C tends to −1 (sharp, not attained at any finite gauge). The proof says nothing new about r=4–31 or any noninteger count.

At fixed t=1/3, use y=1/g, p=y/h, w=1/h+11/120 and U=F/h^7. The four p quarters use closed height tubes [8,35/4], [15/2,35/4], [27/4,35/4], and [25/4,8]. Strict opposite endpoint signs and U_w>0 on each broad tube plus positive-width overlap prove identical physical roots, since at a shared p face the exact same U with the same t and coefficient variables is strictly monotone on the union. Narrowed tubes are strictly signed inside the certified broad intervals, so do not switch roots. The initial p=0 root agrees with the archived high-gauge root; the first p cell maps to y≤35/64<1, with the high-gauge H contained in its broad tube. The exact direct y≤1 pilot has 3K+2ty²J>13/100, giving independent overlap. Monotone y follows from U_w>0 and F_h<0. The compact shifted replay checks S/(-d)^3<0, where C+1=tp S/(-d)^3. At p=0 this is strictly an auxiliary sign; C=-1 in the infinite-gauge limit, also from the archived large-gauge expansion. Each p>0 retained root box gives C<-1. The final j7 guard rechecks exact opposite signs at w=8192/56149+11/120 and 8192/53959+11/120 on p=1, enclosing y=53959/8192…56149/8192 at first entry. At the endpoint F_h+F_y=-h^5 U_w<0 selects the physical first downward entry; strict ratio at that closed endpoint proves only the one-sided bound there. In between, 0<p<1 implies xi=r(h−y)>0.

## Cold replay schedule

Run from sibling directory, standard Python 3.8+, 'python3 -E -B', pinned JSON. For standalone invoke with JSON alone and require exact output 'PASS exact r=3 y in (0,1]: 3K+2ty^2 J > 13/100'. Indexed each j runs JSON j guards, then JSON j cubic; require exact lines 'exact combined endpoints, U_x, G guards passed j' and 'strict sign of auxiliary shifted ratio: negative'. Any strict positive can exit zero but is not a valid negative receipt; stop on absent exact marker or nonzero exit. Each phase cap 30s + 1s/768 MiB. Include all 20 cells in cold schedule, even the two already passed pilots.

- r3_shifted_first_archived_gauge_slab_20261222.py: JSON only.
- r3_shifted_endpoint_0_20261222.py: j=0..3, p=[j/16,(j+1)/16].
- r3_shifted_second_20261222.py: j=0..3, p=[(4+j)/16,(5+j)/16].
- r3_shifted_third_20261222.py: j=0..3, p=[(8+j)/16,(9+j)/16].
- r3_shifted_endpoint_7_20261222.py: j=0..7, p=[(24+j)/32,(25+j)/32]. The j7 guard includes the exact onset bracket.

```
9afbe410c752a199b3375c4b8403166e4a7188f251ed60d15d83087e3c3bba04  axis_exterior_portable.json
772e5ddac291fa12ce92b2ff0a06d02a24802bd9a79851e18b44ef6a72e35acb  axis_exterior_portable.py
b88a2ea9b5038a954518803e3ac0a2fc1c4f83679e0c24912e94ad3c1ce765dd  finite_gauge_portable.py
47c3dc9684851a9b4e8706f04493ab5bb41880f346f78d85db58f3732cd03d10  second_entry_onset_portable.py
b61e46a12772e493ab3f4d9ce79c7ed0a906e2932738445bb29f3d0550de93dc  r3_shifted_endpoint_0_20261222.py
1c9965bd08584ecc3c742600e3c281c2ae7f27affd481fd3a6f0e1cc95512b77  r3_shifted_endpoint_7_20261222.py
8960ef35f54317b3d99090fde3cecbec6a6974e427b2cd50692c793f55839a64  r3_shifted_first_archived_gauge_slab_20261222.py
ff56cb2cb5eff2aefa33baa337bb0dbc5e6f9b3c65acbfee8b1b82adc3015c1d  r3_shifted_second_20261222.py
3260b4d1e97eccb3538e076e4b683a63518608e2245ec2f2db87990d070b2fcf  r3_shifted_third_20261222.py
```

Worker static preparation only. The all-count physical phase orientation and large-gauge normalization are inherited from the existing ordinary-curvature proof; shifted checked cells do not license any other counts.

