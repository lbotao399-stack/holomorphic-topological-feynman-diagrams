# A positive algebraic elementary locus for only the old W→Z primitive

The actual signed n10 fixture, ξ=1000 and g0=1, has at most one dilog master after genuinely integrating W,Z over (0,∞) with X,Y held fixed. This follows from definite_wz_single_dilog_master.md, and its exact coefficient c is the residue of the old W logarithmic one-form at S=S_h. The positive geometry checks in definite_wz_global_conditioning_and_real_master.md show h1>0, a0(Z_h)>0, d1(Z_h)>0 and Δ>0 over the entire positive X,Y quadrant. Thus the possible zero of c is not a singular conic, vanishing external width, change of graph, or change of source.

The raw fixed parameter t means X=Y=t. Using the period lane's immutable actual signed numerator fixtures, direct rational Taylor evaluation in definite_wz_real_elementary_locus_exact_bracket_receipt.json gives:
- t=25/9: c/(-iS_h)<0; residues modulo 1000003 and 1000033 are 903824 and 752732.
- t=5: c/(-iS_h)>0; corresponding residues are 484012 and 27625.

The full exact fractions, not decimal sign estimates, are in the receipt. The function c/(-iS_h) is rational in t and has no pole for t>0. For example, with L=d1(0)h1−d1' h0>0, the explicit residue formula has common denominator bounded by h1^27 L^34. To see the degree, each determinant coefficient in Z and h0,h1 has t degree at most 2, while each p_n coefficient has degree at most 26. In one Taylor term let a+b+c=28−2j be the derivative orders on p_n, on d0^(n−j)a1^(6−j), and on the d1 factor. Clearing fixed h1 powers gives degree bounds 52−2a and 4(n+6−2j)−2b for the first two numerators. The third gives (d1')^c(L/h1)^(7−n−c). Including explicit h1^(2j−29) leaves a term denominator exponent 27−2j in h1. Multiplication by the stated common denominator therefore gives a numerator of degree at most
    (52−2a)+(4(n+6−2j)−2b)+2c+4(41−n−c)+4j=184.
The numerator is nonzero by either rational anchor. By strict opposite signs, at least one positive real algebraic t0 in (25/9,5) has c(t0,t0)=0. For this fixed pair the W→Z conic primitive is entirely elementary, and the genuine inner positive-axis WZ endpoint is obtained by taking limits of that elementary expression. No explicit t0 or multiplicity is asserted.

**Scope boundary:** This is an elementary locus at a **fixed outer (X,Y)** and the full c=0 set has two-dimensional measure zero because its rational numerator is not identically zero. It does not show the fully definite nine-width period is elementary, imply an elementary X,Y integrand on an open set, or give an arithmetic classification of any definite number. Indeed c is generically nonzero and the same exact graph has the genuinely dilogarithmic indefinite master generically. The full directed negative enclosure and this inner-locus statement are different results.

### Independent source replay

Generate `compact_controls.json` using [the original complete-width replay](n10_complete_positive_widths/README.md). Then run `python definite_wz_real_elementary_locus_public_replay.py compact_controls.json 25/9,25/9 5,5`. The independently replayed exact original tensor, rational residue evaluation, and separate Gram checker reproduce the negative and positive anchor signs. This type of elementary specialization concerns the inner W→Z integration with fixed outer arguments, never the fully definite value after X,Y integration.
