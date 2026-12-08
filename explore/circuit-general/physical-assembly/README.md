# Complete physical assembly of a three-dimensional local operator

This independent calculation starts with the original Gaussian edge forms,
the ordered interaction `psi c phi`, and every compatible pairing of its
original field slots. It does not import the existing Wick engine or its
kernel tables until the optional final comparison.

The theory is the perturbative zero-monopole sector of the holomorphic–topological
twist of three-dimensional U(1) gauge theory with one charge-one chiral field,
zero Chern–Simons level and zero superpotential. The fields and normalization
agree with [the existing three-dimensional manuscript](../../../notes/3d-supercharge/paper.tex).
The physical coefficient below is a previously established result, independently
reconstructed here to supply the missing full assembly in
[Paper I](../../../papers/I_circuits/main.pdf), Section 5.

The odd fields are $c,\psi$, the even fields $B,\phi$, and

\[
I=\psi c\phi,\qquad \eta(c,B)=\eta(B,c)=\eta(\phi,\psi)=\eta(\psi,\phi)=1.
\]

The classical differential is

\[
Q_0c=0,\quad Q_0B=-\psi\phi,\quad Q_0\phi=c\phi,\quad
Q_0\psi=-c\psi,\qquad [Q_0,\partial]=0.
\]

## Original kernels and signs

The insertion is vertex 3. Each graph is $K_4$ with its indicated edge
removed; remaining edges are in lexicographic order and oriented from the
smaller vertex to the larger. Sources obey

\[
\lambda_3=-\lambda_0-\lambda_1-\lambda_2.
\]

| Removed edge | Complete bare kernel divided by $\pi$ |
|---|---|
| 01 | $-\lambda_0\lambda_1/3$ |
| 02 | $\lambda_0\lambda_2/3$ |
| 03 | $-\lambda_0\lambda_3/3$ |
| 12 | $\lambda_1\lambda_2/3$ |
| 13 | $-\lambda_1\lambda_3/3$ |
| 23 | $\lambda_2\lambda_3/3$ |

The code evaluates all 30 marked ten-forms from

\[
(t_e d\bar z_e-\bar z_e dt_e)
\wedge(t_e du_e-u_e dt_e/2)
\]

and the grounded-Laplacian means and covariance. With `--symbolic`, every
identity is an equality of rational functions in all five original times
and all three free sources. The resulting orientation signs are

\[
(-1,+1,-1,+1,-1,+1).
\]

Spanning trees give every original current numerator. Splitting the two
two-edge paths and integrating with Euler beta integrals gives the full
source polynomials without fitting any coefficient to a known operator.

## Every contraction and the complete image

The two-loop word is $I_0I_1I_2O$. Contracted pairs move to the front in
original edge order; all surviving fields retain their order. The code
counts inversions of odd letters directly. The exponential of the
interaction contributes $1/3!$. Every color coefficient is one for
the charge-one representation.

| Complete input | Nonzero original pairings | Contribution of each pairing after $1/3!$ | Complete result |
|---|---:|---|---|
| $B^2$ | 12 | $\partial^2c/18$ | $2\partial^2c/3$ |
| $B^2\partial c$ | 12 | $-\partial c\,\partial^2c/18$ | $-2\partial c\,\partial^2c/3$ |
| $B\partial\phi\,\psi$ | 6 | $\partial c\,\partial^2c/36$ | $\partial c\,\partial^2c/6$ |

For the first two inputs each of the three rooted tadpole labelings has
two matter orientations and two assignments of the B slots. For the
third input all six fan contractions contain a first current. Their
complete source polynomials and signs are printed in Paper I's
derivative-fan table in Section 5.
[`certificate.json`](certificate.json) stores every paired slot, sign,
current word, survivor and full output of all 30 contractions.

Writing $\widehat Q_2$ for this rational Wick sum,

\[
O=-\frac12B^2\partial c+B\partial\phi\,\psi,\qquad
Q_0O=-B\partial c\,\phi\psi+B\partial c\,\phi\psi=0,
\]

\[
\widehat Q_2O=
\left(\frac13+\frac16\right)\partial c\,\partial^2c
=\frac12\partial c\,\partial^2c.
\]

The original position integral is $-K/(4\pi)$. Restoring the loop
coupling gives

\[
\left(\frac{\hbar}{2\pi i}\right)^2\frac{-K}{4\pi}
=\frac{\hbar^2}{16\pi^2}\frac K\pi,
\qquad
QO=\frac{\hbar^2}{32\pi^2}\partial c\,\partial^2c.
\]

This is the full perturbative image of this operator. An n-loop graph
consumes $n$ dual fields $B,\psi$ from its insertion, whereas each term
of $O$ contains two. Thus every order above two vanishes. The centered
real Gaussian kills the odd one-loop term. Every classical boundary
contains a matter field; the matter-free terms in $O$ and in its full
image prove that both classes are nonzero in classical $Q_0$ cohomology,
without discarding any field sector. The displayed quantum image is
$Q$-exact by its definition as $QO$.

## Reproduce

From the repository root:

```sh
python3 explore/circuit-general/physical-assembly/verify.py --symbolic --compare
```

The default command also compares all exact outputs with the saved
certificate. `--write` deliberately regenerates that certificate.

| Independent check | Exact result |
|---|---:|
| Marked Gaussian identities at arbitrary times and sources | 30 |
| Full bare, first-current and second-current polynomials compared with earlier tables | 126 |
| Complete original contraction records | 30 |
| Monomials with at most three letters and total derivative order at most two | 169 |
| Literal single-edge contraction versus the stated tree differential | 169 agreements |
| $Q_0^2$ failures in that declared finite set | 0 |
| $Q_0\widehat Q_2+\widehat Q_2Q_0$ failures in that set | 0 |

The Ward tests keep their declared finite range. The general descent
identity is supplied by the higher-operation construction; these tests
are not presented as a replacement for that theorem. The all-order
truncation on the displayed O is the separate exact field-counting
argument above. No new credit for the previously known physical
coefficient is asserted here; the deliverable is the independently
reconstructed physical assembly and its integration into Paper I.
