"""Cold checks of the mixed box-face Stiefel Gram and scaled mean formulas."""
from itertools import combinations
import numpy as np

rng = np.random.default_rng(71029)
maxerr = np.zeros(3)
ranks = set()
for case in range(96):
    v = 3 + case % 5
    edges = list(combinations(range(v), 2))
    B = np.zeros((len(edges), v))
    for e, (i, j) in enumerate(edges):
        B[e, i] = 1
        B[e, j] = (-1 if case % 3 == 0 or rng.random() < .5 else 1)
    k = (case // 5) % (v+1)
    G, H = B[:, k:], B[:, :k]
    n = len(edges)
    if G.shape[1] and np.linalg.matrix_rank(G) < G.shape[1]:
        continue
    _, _, vh = np.linalg.svd(G.T, full_matrices=True)
    C = vh[G.shape[1]:,:]
    m = len(C)
    ranks.add(m)
    t = np.exp(rng.uniform(-2, 2, n))
    A = G.T @ (G/t[:, None])
    Ainv = np.linalg.inv(A)
    x = rng.normal(size=k)
    p = rng.normal(size=G.shape[1])
    v_fixed = H@x
    jx = (v_fixed-G@Ainv@(G.T@(v_fixed/t)))/t
    jk = (G@Ainv@p)/t
    j = jx + 1j*jk
    y = np.sqrt(t)*j
    F = np.sqrt(t)[:, None]*C.T
    R = np.linalg.cholesky(F.T@F)
    Rinv = np.linalg.inv(R)
    Q = F@Rinv.T
    P = Q@Q.T
    gauss = (G/t[:,None]) @ Ainv @ (G/t[:,None]).T
    E = np.dot(t*jx,jx)+p@Ainv@p
    maxerr[2] = max(maxerr[2], abs(np.vdot(y,y)-E)/max(1,E))
    DQ = np.zeros((n,n,m))
    dy = np.zeros((n,n),dtype=complex)
    for a in range(n):
        dq = np.zeros_like(Q)
        dq[a] = Q[a]/(2*t[a])
        DQ[a] = dq-P@dq
        dj = gauss[:, a]*j[a]
        dj[a] -= j[a]/t[a]
        dy[a] = np.sqrt(t)*dj
        dy[a,a] += j[a]/(2*np.sqrt(t[a]))
        lhs = -(Rinv@C[:,a])*j[a]
        rhs = 2*Q.T@dy[a]
        maxerr[0] = max(maxerr[0], np.linalg.norm(lhs-rhs)/max(1,np.linalg.norm(lhs)))
    for a,b in combinations(range(n),2):
        raw = gauss[a,b]*(np.outer(C[:,a],C[:,b])-np.outer(C[:,b],C[:,a]))/2
        lhs = Rinv@raw@Rinv.T
        rhs = 2*(DQ[a].T@DQ[b]-DQ[b].T@DQ[a])
        maxerr[1] = max(maxerr[1],np.linalg.norm(lhs-rhs)/max(1,np.linalg.norm(lhs)))
assert min(ranks) == 0 and max(ranks) >= 10, ranks
assert max(maxerr) < 2e-12, maxerr
print("Checked cycle ranks:", sorted(ranks))
print("Maximum relative mean, covariance, and phase-energy residuals:", maxerr)
