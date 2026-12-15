"""Q2: physical D8 counterterm for orientifold stacks.  T_phys = Sym tr_V X^5 (V = vector / fundamental of
so(n) on O8^-, sp(2n) on O8^+).  Check tr_V X^5 = 0 identically (integer matrices, exact), hence J_1^{D8} = 0."""
import numpy as np
from d8_lib import Log
log = Log(__file__)
rng = np.random.default_rng(1)
for n in range(2, 19):
    ok = True
    for _ in range(20):
        A = rng.integers(-5, 6, size=(n, n)).astype(object)
        X = A - A.T                                            # so(n)
        ok &= (np.trace(np.linalg.matrix_power(X, 5)) == 0)
    okp = True
    if n % 2 == 0:
        m = n // 2
        J = np.block([[np.zeros((m, m), dtype=int), np.eye(m, dtype=int)], [-np.eye(m, dtype=int), np.zeros((m, m), dtype=int)]]).astype(object)
        for _ in range(20):
            S = rng.integers(-5, 6, size=(n, n)).astype(object)
            S = S + S.T
            X = J.dot(S)                                       # sp(n): X^T J + J X = 0
            assert not np.any(X.T.dot(J) + J.dot(X))
            okp &= (np.trace(np.linalg.matrix_power(X, 5)) == 0)
    log('n = %2d: tr X^5 = 0 on so(%d): %s' % (n, n, ok) + ('; on sp(%d): %s' % (n, okp) if n % 2 == 0 else ''))
log.close()
