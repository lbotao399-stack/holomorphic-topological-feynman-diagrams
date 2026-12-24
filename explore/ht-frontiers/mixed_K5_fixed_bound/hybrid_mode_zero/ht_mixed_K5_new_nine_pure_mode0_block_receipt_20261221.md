# Nine disjoint PURE mode-0 replacement blocks for fixed mixed K5

Canonical Schwinger label 2244343341, real fixed physical P+Q.
These nine kept-pair blocks are **disjoint from** the earlier nine
all-mode replacements, whose direct charges remain unchanged.
Only the mode-0 contribution is replaced here; higher angular modes
on these blocks are retained in the archived correction sum.

Direct batch source ht_mixed_K5_mode0_shared_spare_batch_upper_replay_20261221.cpp,
SHA-256 c9ddd5b7d7902c662f86d91b592ac6293cd0e3bc81b8109ec526318dc1052449.
Compile g++ -O3 -std=c++17 -fno-fast-math. Cold command (relative
offset here is y-index minus x-index):
  binary 4 128 64 64 80 80 -31 80 80 1 80 64 -31 80 64 1 64 80 -31 64 80 1 64 64 -63 64 64 33 48 48 33
EXIT0 32.099s wall. Uses the genuine shared balanced spare factors,
quartic \(J_0(m)\) upper, and separately bounded tail on every
block. 109 cached retained views hit and 51 missed, cache cap 4;
86,016 shared rectangular dots versus 92,160 independent dots.

Pure archived charges use the separate reporter SHA
843128be6c6189e37beccebb40e6a0eb7c0bc4250f66ba715cf131391029566d (actual full digest below),
called charges with the first three table columns as macro starts.
EXIT0 44.141s wall, all three original main CRT row pairs
(554486,1533033), (648399,1693804), (444059,1314019) match exactly.
No higher-mode correction was computed for these individual charges.

| Kept radial starts i,j | archived x−y offsets | direct y−x start | archived pure-main charge, printed | direct pure-main competitor, printed |
|:--|:--|--:|--:|--:|
|80,80|0..31|-31|.0034947854600561167|.0032940817291802651|
|80,80|992..1023|1|.0034334238191340788|.0032728944588384097|
|80,64|0..31|-31|.0034719090106323427|.0033342338909123138|
|80,64|992..1023|1|.0034132671233136872|.0033433898909124168|
|64,80|0..31|-31|.0034562395913759038|.0032816773550274152|
|64,80|992..1023|1|.0034231140671894707|.0032638314925296681|
|64,64|32..63|-63|.0033672423091453776|.0031113207643821738|
|64,64|960..991|33|.0032616641341520558|.0031291970761097580|
|48,48|960..991|33|.0035182791964471858|.0033697773814666964|

Cold archive selected total .030839924710791996; direct aggregate
.029400404039359375, outward .02940040403935940. The roughly
.00143952067143 improvement is diagnostic until the compatible
untouched compact sum is directly recertified. Both numbers here
are **pure-mode0**. They are not compared to an all-mode charge.

## Exact mode-dependent untouched mask

The previous nine all-mode replacements remain:
for each i,j in the union of starts 48 and 64, remove offsets
0..31 and 992..1023 in both modes, and additionally remove i=j=48,
k=32..63 in both modes. The new nine from the table above are
removed from mode0 only. Algebraically with
\(x_a\Leftrightarrow64\le i<80\), \(x_b\Leftrightarrow48\le i<64\),
\(x_c\Leftrightarrow80\le i<96\) and analogues for y:
* old9 = ((xa or xb) and (ya or yb) and (k<32 or k>=992))
  or (xb and yb and 32<=k<64);
* new9 = (((xc and (yc or ya)) or (xa and yc)) and
  (k<32 or k>=992)) or (xa and ya and
  (32<=k<64 or 960<=k<992)) or (xb and yb and 960<=k<992).
The two masks are disjoint, and the new numerics implement a
runtime guard for this. Main sends an exact positive term to
the untouched sum only if not old9 and not new9. Correction
does so whenever not old9, including ALL higher-mode contributions
on new9. This is stronger bookkeeping than subtracting separately
rounded charges. Complement source
ht_mixed_K5_quartic_compact_except_nine_joint_nine_mode0_20261221.cpp
SHA-256 2959fc1910f4a730d0627d69c06b859a7a3489c54d96bbdad4343d344aaa8500;
compile as above, no args. Its weaker built-in printed rim is
not used. Total full upper must combine untouched main/correction,
original nine all-mode direct charges, new nine pure-main charges,
the independent entire real rim and analytic base.

Full selected pure archived charge source SHA-256:
843128be6c6189e37beccebb40e6a0eb7c0bc4250f66ba715cf131391029566d
