# Exact Hermite decomposition and staged checker

The anchor contact divided by pi has the form
```
A_alg + B_alg M + (R_alg + S_alg M) Log_lift K,
```
where M is the already defined Euler master, K is the exact product of the two oriented conic endpoint cross ratios, and the logarithm means the sum of the continuously evaluated two arc logarithms. The equality of full restored residues across the halves is used here. The residue multiplying M is nonzero; since the compatible master is transcendental by the earlier Hermite–Lindemann argument, the combined coefficient is nonzero. K is not a root of unity, and in particular no lifted logarithm of K can be zero. Thus the isolated logarithmic endpoint term does not cancel. This does not settle any arithmetic property of the full contact, which also has the two displayed algebraic primitive endpoint terms.

## Rational reduction directly in t

On y²=Q(t), the differential dlog R_e with divisor (i,2)-(i,-2) is exactly 2 dt/[(t-i)y]. This follows by checking its two residues and absence of other poles; subtracting from the corresponding logarithmic differential on a genus-zero compact conic leaves no holomorphic differential. Strip the common scalar -e pi 8^7 sqrt(32)/(2 C), C=3/2, from one half and one packet channel. The remaining form is
```
H dt / [B y],
L=t-i, D=L^13 Q^6, B=L D,
H=sum_{n,k} [ f_{n,k} 4^(6-k) / ((k-13/2) 2^(n+1)) ]
    t^(12-n-k) (t²-1)^n (t+i) Q^k.
```
Here the factor t+i results from ds/dt=(t-i)(t+i)/(2t²). If x(t) denotes the numerator of a rational algebraic primitive y x(t)/D, then the residual reduction identity is
```
H = L Q x' - [13 Q +(11/2)L Q'] x + 2 res D.
```
The last term on the right is the logarithmic form after multiplying by B. The rational primitive can have at most a pole of order thirteen at t=i and order six in Q, and must remain bounded at infinity, so deg x<=24. The resulting 26 by 26 system in the 25 coefficients of x and res is square: deg H<=25 by the packet degree bound, and the leading degree 26 cancels from the image of x=t^24. It is injective because a zero differential has zero residue, after which y x/D would have to be constant, impossible for nonzero rational x under the conic sheet involution. Thus the system can be solved deterministically without any transcendental symbolic integration. Its residue agrees with the local Laurent residue checker by construction.

The exact algebraic endpoint terms needed are y x/D at each transported endpoint separately, using the known algebraic t values and square-root lifts, for each side and channel. Multiply each endpoint difference and each residue by the stated common scalar, with pi removed when reporting the above decomposition. The logarithm winding is still determined by the actual conic arcs; arbitrary principal endpoint logarithms generally do not preserve it. The staged checker produces x and res, not the asymptotic field claims or the endpoint logarithm evaluation.

Replay proposal, not yet run:
```sh
python ht-h2-contact-anchor-hermite.py ht-h2-contact-anchor-packet-v2.json
```
This uses exact Gaussian and quadratic algebraic coefficients over Q(i,sqrt(2)), with a canonical packet digest. No physical Gaussian contour equivalence or arithmetic class of the total contact is claimed.
