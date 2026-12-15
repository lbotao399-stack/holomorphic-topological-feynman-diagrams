r"""(1,1), k = 2 test graphs: external vertex a = 0 at x = (z, zb, u), root r = nv-1 at 0; others integrated.
delta = 2|V| - 3 - |I|."""
import sympy as sp

from nl_ht import omega_pos

GRAPHS = {
    # delta = 0
    "edge": (2, [(0, 1)]),
    "triangle": (3, [(0, 1), (0, 2), (1, 2)]),
    "diamond_22": (4, [(0, 1), (0, 2), (1, 2), (1, 3), (2, 3)]),   # K4-(0,3): a, r of degree 2, non-adjacent
    "diamond_33": (4, [(0, 1), (0, 2), (0, 3), (1, 3), (2, 3)]),   # K4-(1,2): a, r of degree 3, adjacent
    "diamond_32": (4, [(0, 1), (0, 2), (0, 3), (1, 2), (2, 3)]),   # K4-(1,3): a degree 3, r degree 2
    # delta = 1
    "path": (3, [(0, 1), (1, 2)]),
    "C4_opp": (4, [(0, 1), (1, 3), (0, 2), (2, 3)]),
    "C4_adj": (4, [(0, 3), (3, 1), (1, 2), (2, 0)]),
    "paw_t1p": (4, [(0, 1), (0, 2), (1, 2), (2, 3)]),             # triangle 0,1,2; pendant 2-3; a = t1, r = p
    "paw_cp": (4, [(0, 3), (0, 1), (0, 2), (1, 2)]),              # a = c (degree 3), r = p
    "paw_t1t2": (4, [(0, 3), (0, 2), (3, 2), (2, 1)]),            # a = t1, r = t2, pendant 1 internal
    # delta = 2
    "path2": (4, [(0, 1), (1, 2), (2, 3)]),
}

z, zb, u = sp.symbols("z zb u")


def tsyms(N):
    return list(sp.symbols("t0:%d" % N, positive=True))


def lsyms(nv):
    return {v: sp.Symbol("l%d" % v) for v in range(1, nv - 1)}


def config(name, mode="both", tvals=None):
    """mode 'both': a fixed in both directions (A_Gamma); 'uline': a on the u-line through r (hol fixed, real integrated);
    'zplane': a in the plane u = 0 (real fixed, hol integrated); 'bulk': a integrated in both (k = 1)."""
    nv, edges = GRAPHS[name]
    N = len(edges)
    t = tsyms(N) if tvals is None else list(tvals)
    r = nv - 1
    lam = lsyms(nv)
    la = sp.Symbol("la")
    Fh, Fr_ = {0, r}, {0, r}
    if mode == "uline":
        Fr_ = {r}
    elif mode == "zplane":
        Fh = {r}
    elif mode == "bulk":
        Fh, Fr_ = {r}, {r}
    srch = dict(lam)
    if 0 not in Fh:
        srch[0] = la
    Xh = {r: (0, 0)}
    if 0 in Fh:
        Xh[0] = (z, zb)
    Xr = {r: 0}
    if 0 in Fr_:
        Xr[0] = u
    dbh = {0: N} if 0 in Fh else {}
    dbr = {0: N + 1} if 0 in Fr_ else {}
    spec = [("hol", Fh, Xh, srch, dbh), ("real", Fr_, Xr, {}, dbr)]
    return nv, edges, t, lam, la, spec


def build(name, mode="both", c=sp.Rational(1, 2), tvals=None):
    nv, edges, t, lam, la, spec = config(name, mode, tvals)
    pref, expo, form, ds = omega_pos(nv, edges, t, spec, c)
    return dict(nv=nv, edges=edges, N=len(edges), t=t, lam=lam, la=la, pref=pref, expo=expo, form=form, ds=ds,
                spec=spec)
