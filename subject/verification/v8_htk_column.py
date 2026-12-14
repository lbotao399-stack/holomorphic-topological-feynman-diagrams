"""External comparison column only: htk.kernel_exact on the instances computed independently in v2/v7.
(This is the only script of subject/verification that imports htk.)"""
import sys
import time
from fractions import Fraction as Fr

from htk import kernel_exact
from htk.graph import Graph

T0 = time.time()


def log(*a):
    print(*a, flush=True)


# Exercise 1 polygons, lambda_v^i = (-1)^{vi} (v+2)^i (nonzero determinant)
for H in range(2, 6):
    edges = [(k, k + 1) for k in range(H)] + [(H, 0)]
    G = Graph(H + 1, edges)
    lam = [[Fr((v + 2) ** i * (-1) ** (v * i)) for i in range(H)] for v in range(H)]
    import sympy
    detl = sympy.Matrix([[lam[v][i] for v in range(H)] for i in range(H)]).det()
    K = kernel_exact(G, lam)
    log(f"polygon H={H}: htk K = {K}; (-1)^H det/H! = {(-1)**H * Fr(int(detl)) / sympy.factorial(H)}")
G = Graph(2, [(0, 1), (0, 1), (0, 1)])
log(f"theta (H,T)=(0,1): htk K = {kernel_exact(G, None, T=1)}")
G = Graph(4, [(0, 1), (0, 2), (1, 2), (1, 3), (2, 3)])
lam = [[Fr(1)], [Fr(-2)], [Fr(3)]]
log(f"K4-e (H,T)=(1,1), lambda=(1,-2,3): htk K(m=0) = {kernel_exact(G, lam, T=1)}; "
    f"K(m=y_(1,2)) = {kernel_exact(G, lam, T=1, powers={(2, 0): 1})}")
log(f"total {time.time()-T0:.1f}s")
