# Structural table for all mixed labels with three unsourced ears

Use the rank-four nonparallel graph, original time order and hol data of NONPARALLEL_RANK4_EXACT_THREE_WAVE_CORNER_SUM.md. Label its three central edges by \(b_0,c_0,e_0\in\{\pm1\}\), + for Neumann. Write \(X_0,Y_0,Z_0\in\{\pm1\}\) for the common labels of the two segments of each ear x,y,z. Indeed the parity rule \((-1)^{1+\mathrm{outdeg}}\prod\chi\) gives even unsourced ear profiles precisely when the two labels agree; an incompatible constant at an ear is projected to zero already at finite cutoff. There are \(2^6=64\) compatible labelings with labeled ears. The only nontrivial rooted directed graph automorphism preserving the hol data is x↔y, which exchanges paired time blocks evenly; the root and two junctions have distinct degrees and cannot exchange. Thus there are 48 graph-orbits. The required parities of F(u),G(w) are \(b_0e_0X_0Y_0\) and \(-c_0e_0Z_0\).

All limits here are normalized inward lower-chain periods for bounded continuous compatible F,G. The affine greedy theorem supplies the full signed exhaustion independent of label choices. The following is a reduction into reusable kernel templates, not a claim that all retained kernels are analytically independent or that every frequency is nonzero.

## Table and complete symbolic combination

| Lower group | Exact rule |
|---|---|
| Total collapse | \(-\pi^2 F(A)G(A)/9\) for every compatible labeling. |
| S2, S3, S4 | respectively \(-(\pi^2/3)F(A)G(A)\) times \(Y_0Z_0,X_0Z_0,X_0Y_0\). Only the two outer reflected return weights matter; the anchored low representative is direct. |
| e singleton | zero for every labeling, by the residual hol source \(-3/2+s_x+s_y+s_z\) and exact unsourced split midpoint at fixed totals, imagewise. |
| b singleton and S1 | zero if \(c_0=e_0\); otherwise both use the same one-ear outer quotient \(Q_{\rm out}=-(\pi e_0/2)\int H_{Z_0,A} G\), multiplied by \(F(A)(-\pi X_0Y_0)\) for b and \(F(A)(-\pi/3)\) for S1. |
| c singleton | zero if \(b_0\ne e_0\); otherwise \(-8e_0Z_0 G(A)\int V_{X_0,Y_0,A} F\). |
| x pair \(a_1,d_1\) | both exchange-zero if \(X_0=b_0\); otherwise their **sum** is the u-segment template below with survivor label \(X_0\) and other labels \(Y_0,Z_0,e_0\). |
| y pair \(a_2,d_2\) | same by automorphism with x,y interchanged. |
| z pair \(a_3,d_3\) | both exchange-zero if \(Z_0=c_0\); otherwise their **sum** is the w-segment template below with survivor label \(Z_0\) and other labels \(X_0,Y_0,e_0\). |

Use \(\mathcal B_\chi(d;h)=(A-d)/\sqrt{(A-d)^2+h}+\chi(A+d)/\sqrt{(A+d)^2+h}\). The two one-junction scalar kernels are
\[
H_{\chi,A}(w)=A\int_0^\infty \frac{h\mathcal B_\chi(w;h)}{([(A-w)^2+h][(A+w)^2+h])^{3/2}}\,dh,\quad
V_{X_0,Y_0,A}(u)=\frac{A\pi^2}{16}\int_0^\infty \frac{h\mathcal B_{X_0}(u;h)\mathcal B_{Y_0}(u;h)}{([(A-u)^2+h][(A+u)^2+h])^{3/2}}\,dh.
\]
They have parities \(\chi\) and \(X_0Y_0\), respectively. Thus b/S1 do pair with their admissible G when \(c_0\ne e_0\); their direct e alternative is killed by the earlier determinant reflection gate. The factor \(X_0Y_0\) in the b inner period is the product of the two return-reflection sign ratios relative to all D. The c star keeps only reflected e and returns along z, producing sign ratio \(e_0 Z_0\) relative to all D. A mismatch with F kills c by parity. The two H folds and the three unordered V products are genuine nontrivial scalar kernels: the plus fold is positive for A>0, the minus fold is strictly negative on the positive half-line, and their stated parity factors are exactly the only parity losses in those scalar terms. Absolute convergence follows from bounding every folded residual by two absolute unweighted heat terms, as in the two earlier quotient proofs.

The common atomic weight in the full period is \(-\pi^2 F(A)G(A)[1/9+(X_0Y_0+X_0Z_0+Y_0Z_0)/3]\). It is \(-10\pi^2/9\) times the source values if the three ear labels all agree, and \(+2\pi^2/9\) times them otherwise. The full result is the atomic weight plus all eligible non-atomic table entries. In particular only the two opposite block assignments have no eligible non-atomic template.

## Universal w-segment template

Take residual base-time order \((b,X,Y,c,e,L)\), with L the segment surviving the z normal, and choose tree b,c and the contracted segment direct before contraction. In conductances use \(P=g_b+g_X+g_Y,\ Q=g_c+g_L,\ j=g_e,\ \Delta=PQ+j(P+Q)\). Put
\[
A_w=\frac{PQ+j(Q-P)}{\Delta^2},\qquad
B_w=-\frac{2P(P+j)}{\Delta^2}.
\]
The real residuals in this order are \(A-u,\ A-\sigma_xu,\ A-\sigma_yu,\ A-w,\ u-\sigma_e w,\ A+\!w\). **L is forced reflected pointwise** by the exact four-slot factor \(z_X z_Y(z_L-\sigma_L z_c)[A_w z_e+(A_w-B_w)z_b]\); direct L gives zero before integration. Define the measure over u,w and positive conductances with shapes \(3/2\) at b,c,e,L, \(1/2\) at X,Y, and Gaussian \(\exp(-\sum g_T z_T^2)\). The z-pair sum is
\[
\frac{2A Z_0}{\pi}\sum_{\sigma_x,\sigma_y,\sigma_e} w_{X_0}(\sigma_x)w_{Y_0}(\sigma_y)w_{e_0}(\sigma_e)
\int F(u)G(w)\frac{z_X z_Y[A_w z_e+(A_w-B_w)z_b]}{\Delta}\,d\mu ,
\]
where \(w_\chi(+1)=1,w_\chi(-1)=\chi\). This is the c-only compact transform before assigning its three image weights. Reflecting w, exchanging c and L (their conductance shapes agree), and reversing the e image proves its kernel parity \(e_0\) at w; this agrees with \(-c_0e_0Z_0\) when unprotected. No additional parity zero is forced by this reflection.

## Universal u-segment template (new)

Use residual base-time order \((b,L,Y,c,e,Z)\) when x is contracted. Tree b,c and the collapsed segment are direct. In the hol rows order the two surviving y,z split rows first, followed by original x-path-minus-b and b+e-minus-c residual rows. The permutation is even. Let \(P=g_b+g_L+g_Y,\ Q=g_c+g_Z,\ j=g_e\). Write \(D_u=dL/L-db/b,\ B=db/b-de/e,\ C=de/e-dc/c\) with these differentials taken in time coordinates. The hol potentials at effective sources \((l,\mu)\) are \(U=((Q+j)l+j\mu)/\Delta,\ W=(jl+(P+j)\mu)/\Delta\). The two residual rows have wedge \(U D_u\wedge(UB+WC)\). The first x normal contracts x into the root and the second into u, so \(l=s_y\) or \(1+s_y\); \(\mu=-3/2+s_z\) in both. The oriented difference of the quadratics is exactly the l derivative at \((l,\mu)=(1,-1)\) after split averaging. This gives coefficients
\[
A_u=2Q(Q+j)/\Delta^2,\qquad B_u=(-PQ+j(Q-P))/\Delta^2
\]
on \(D_u\wedge B,D_u\wedge C\), respectively. The sign of the \(-PQ\) here is different from the w-segment derivative.

The a1 original zero-based normal index is one, with \(-dx\), and d1 index is two, with \(dx-du\) in direct gauge. Moving the normal first, restoring x after u,w, and imposing its inward face orientation gives respectively -,+. After removing normal, y,z convolutions cross 2 and 5 previously retained real factors, restoring u,w first is even, and the two Gaussian convolution negatives cancel. Moving the two split slots first crosses the same 2+5 times. Thus the signs remain -,+ with common magnitude \(16/\pi\); hol complementary sign is the original +. The y formula is transported by the exact automorphism x↔y, not assigned an independent sign by comparison with a numerical result.

In split-first log-time order, the four hol/spatial minors factor
\[
z_Y z_Z(z_L-\sigma_L z_b)[B_u z_e+\sigma_e(A_u-B_u)z_c].
\]
This is the analogue of the w gate, now proving **reflected L** at the u junction. After the gate the real residuals are \(A-u,\ A+u,\ A-\sigma_y u,\ A-w,\ u-\sigma_e w,\ A-\sigma_z w\). Use the same conductance measure rule (shape \(3/2\) at b,c,e,L; \(1/2\) at Y,Z). The x-pair sum is
\[
\frac{2A X_0}{\pi}\sum_{\sigma_y,\sigma_z,\sigma_e}
w_{Y_0}(\sigma_y)w_{Z_0}(\sigma_z)w_{e_0}(\sigma_e)
\int F(u)G(w)\frac{z_Y z_Z[B_u z_e+\sigma_e(A_u-B_u)z_c]}{\Delta}\,d\mu .
\]
This remains convergent as the actual contracted density by affine exhaustion; per-slot integrals need not independently converge at all time boundaries. Exchanging b,L, reflecting u and flipping both e and y images shows kernel parity \(-e_0Y_0\) in u, in agreement with \(b_0e_0X_0Y_0\) once \(X_0=-b_0\). If x,y are both unprotected, their labels agree and their pairs contribute twice this same template. No global cancellation of a transverse pair is inferred from this gate.

## Counts and what “different integral” means

Over the 48 graph-orbits b/S1 is retained in 24, c in 24, the z pair in 24. The number of eligible transverse pairs is 0,1,2 in 16,16,16 orbits, respectively. Counting b/S1 as one template and one/both transverse pairs as one presence, 2,10,18,14,4 assignments have respectively 0,1,2,3,4 non-atomic template families retained. These counts are of the exact structural reduction; a profile value, linear pairing or untested additional symmetry can still make a particular period zero.

There are just **four reusable non-atomic templates**: H, V, and the two segment orientations u,w. Without recomputing for each label orbit, there are two sign specializations of H and three of V. For u there are at most eight signed image combinations (bits \(Y_0,Z_0,e_0\)); for w there are at most six (unordered \(X_0,Y_0\) and \(e_0\)). The segment's own label merely multiplies the reflected survivor; central labels b,c are direct and impinge on the template through parity and eligibility only. Equivalently, the hard u template can be tabulated as eight fixed primitive sign channels and recombined by its image characters. For w, combine the x/y ± assignments into ++, -- and opposite, and multiply by the two e images; opposite contributes total label coefficient \(X_0+Y_0\) and vanishes identically when the labels disagree. This gives six fixed primitive Beta/Gaussian channels. They are reusable kernel/primitive counts (14 hard slots), not a proof that no further analytic identities can reduce the number; e.g. for a chosen parity profile some image channels can be paired by reflection. No unrestricted assertion of nonzero a3/d3 or transverse contributions in all these structurally retained assignments is made.
