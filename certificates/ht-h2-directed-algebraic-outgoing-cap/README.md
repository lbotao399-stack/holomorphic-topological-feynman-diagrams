# Explicit nonzero outgoing cap for the signed H2 wall crossing

For the actual ordered signed H2 numerator, the fresh outgoing one-edge primitive at the algebraic cap below has a directed enclosure

    real: [-0.41683251561, -0.41682677815]
    imag: [-1.16289142197, -1.16288568450].

The exact dyadic endpoints are in the [receipt](check.log). This is an explicit pointwise cap for the compact complex crossing framework, not the integral over all outgoing fibres, the glued cycle, a physical real-cut subtraction, or a closed elliptic period value. The algebraic cap here is distinct from the fixed A=2, E=1 directed real contact calculation.

## Cap and branches

Use A=1, E=1/2, z0=1/2 and t=801/1000. Let

    B=3/(2 sqrt(2)),  a=exp(i pi t/2),  b=B exp(-3 i pi t/4),
    beta=b/a, kappa=-Re(beta),
    r=sin(pi/800)/(4 B sin(801 pi/2000)),
    K=1+2 b r, D=K x+beta r, X=2 kappa r, Dout=D(X).

The root D=0 has crossed the original real-width path; the fresh outgoing arc passes above the puncture in D/K. On x=0 the continuing U=b z0 r has argument -3 pi t/4. Dividing by a z0 gives the incoming D argument -5 pi t/4=-pi-pi/800. The upper horizontal traversal in D/K retains that determination, one full turn below the principal incoming branch. At Dout, Re Dout>0, the fresh square root is minus the principal square root. The lower bypass has the opposite lift. The displayed value uses only the fresh primitive and does not include a relative-cycle factor.

Let Vedge=ab+(a+b)/2. At the reference edge for theta=pi t/4, the imaginary part of Vedge is strictly negative after t=0, and the rotating real part Re(exp(i theta)Vedge) is at least (B-1)/2. Moving the second width from zero to r along x=0 perturbs Vedge by at most 3Br/2, smaller than this uniform lower bound, so this anchor transport does not change its continuation. At the target, |Vedge|>1/2 and its perturbation is <1/4 on the whole |D|<=1/16 disk. This identifies the V root from the anchor; direct checks give Im V(0)<0 and |V|<2 on that disk. T=a+b+ab follows the compatible lower-half-plane path with Re T>1/2 at the target. The angular master there is sqrt(T) times the principal logarithm of (1+sqrt(1+T))/sqrt(T); the checker verifies the logarithm quadrant. It is the continuing integral of (1+w^2/T)^(-1/2) over 0<=w<=1 and consequently has modulus at most one at this cap.

## Exact evaluation with a certified tail

The pinned table has 15,842 signed rows; evaluated at x=x0+x1 D/Dout, they can be collected into 868 dynamic buckets. The exact rational/master channel recurrence and literal width monomials give a numerator of degree 14. The outgoing one-form is g(D) D^(-11/2) dD. Expanding V^(-11/2) by its binomial recurrence and including dx=dD/K and U=(a z0)D leaves the odd primitive with coefficient denominators n-9/2. The branch multiplier is Dout^(-4)/sqrt(Dout)_fresh.

On the Cauchy disk every width factor has modulus below 2. The checker forms the finite absolute row majorant Brow using the exact signed coefficient magnitudes and the rational/master recurrence majorants. The bounds |V|>1/4, |a z0|=1/2, |K|^-1<2 and the master modulus give |g|≤2^20 Brow. Since |Dout|>1/6400 and 16|Dout|<1/4, the omitted primitive starting at n=N is bounded in modulus by 2^(82+b-2N), where b is the bit length of the ceiling of Brow. Here b=76 and N=119, so an outward error of 2^-80 is added separately to both dyadic components. No comparison of floating truncations is used to infer nonvanishing.

Replay: `python3 -u check.py rows.tsv` with Python and SymPy. Isolated replay matched the directed output; the supplementary disk and anchor checks leave the same result. The table is SHA-256 pinned by the checker.
