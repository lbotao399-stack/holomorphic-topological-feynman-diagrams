# Fast exact Catalan-native mode j=31 regional candidate; pre-Go only

This is an unexecuted replacement candidate for the previously timed-out native residue loops, not a rerun of those loops. It uses the exact closed Catalan numerator and manifest positive rising-factorial rows. It keeps the original physical regional checker and the same single candidate cutoff 1/64.

For d=j+1, let A_r and B_r be coefficients of (1-t)^(-d)(1-2t)^(-4) and with the last exponent -3, respectively. Exact Lagrange change q=4t(1-t) gives the positive row
  gamma_(j,k)=4^(-j)/(2k!) *
      [k(A_r+B_r)+A_(r-1)+2B_(r-1)], r=j+1-k,
where negative-index coefficients vanish. A_r has a second-order integer recurrence by logarithmic differentiation and B_r=A_r-2A_(r-1). The resulting native density is expanded exactly from the positive sum of beta-kernel monomials. Independently the script evaluates the original closed Catalan numerator at p=0,-1,...,-d using the exact Lagrange moment polynomials; all gamma entries must match the signed finite-difference transform. A separate exact Mellin mass evaluation must equal direct integration of the generated polynomial. No sample parity substitute is used.

The checker is byte-identical to the earlier j31 narrow candidate and verifies true masses, exact quotient degree, an independent Bernstein transform, and all three strict regional signs. The native payload slices are exact rational JSON in the same original layout: low a0..a32, high a33..a65 preceded by 33 zeros.

One invocation only after separate Go, with an existing empty output directory:
    bash run-once.sh /path/to/existing/output-directory

The exact native generator and exact regional checker are separate sequential five-second stages. First failure stops and publishes nothing; authentic signed slices are archived only on complete pass. No cutoff adjustment, timeout extension or retry is implied. Only a complete strict physical pass would certify a unique ordinary Gaussian-smoothed peak at j=31 by the previous integrating-factor/confluent TP3 proof.
