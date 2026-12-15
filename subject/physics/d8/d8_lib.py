"""Shared helpers for subject/physics/d8.  Imports the cs-class engine read-only; logs go to this folder.
Samples / evaluate / evaluate_d / theta_cochain: verbatim logic of explore/taxonomy/cs-class/small_N.py
(that file runs at import, so the functions are reproduced here)."""
import os
import sys
import time
import itertools
from itertools import combinations, combinations_with_replacement
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
CS = os.path.join(ROOT, 'explore', 'taxonomy', 'cs-class')
if CS not in sys.path:
    sys.path.insert(0, CS)
import numpy as np
from fractions import Fraction as Fr
import common
from common import PRIMES, np_rank_mod, np_solve_mod, ratrec, crt_pair
import colour as col
import trace_complex as tc
import cartan_lib as cl

H = 4
P8 = {((0, 1, 2, 3), (4, 5, 6, 7)): 1}


class Log:
    def __init__(self, script):
        name = os.path.splitext(os.path.basename(script))[0] + os.environ.get('LOG_SUFFIX', '')
        self.f = open(os.path.join(HERE, name + '.log'), 'w')
        self.t0 = time.time()
        self('# %s  %s' % (name, time.strftime('%Y-%m-%d %H:%M:%S')))

    def __call__(self, *a):
        s = ' '.join(str(x) for x in a)
        print(s, flush=True)
        self.f.write(s + '\n')
        self.f.flush()

    def close(self):
        self('# done in %.1f s' % (time.time() - self.t0))
        self.f.close()


def rand_sl(N, rng):
    X = rng.integers(-3, 4, size=(N, N)).astype(np.int64)
    X[N - 1, N - 1] -= np.trace(X)
    return X


class Samples:
    def __init__(self, k, N, S, rng, p, base=None):
        self.k, self.N, self.S, self.p = k, N, S, p
        if base is None:
            self.X = np.array([[rand_sl(N, rng) for _ in range(k)] for _ in range(S)], dtype=np.int64) % p
            mom = rng.integers(-3, 4, size=(S, k - 1, H))
            self.P = np.concatenate([mom, -mom.sum(axis=1, keepdims=True)], axis=1).astype(np.int64)
        else:
            self.X, self.P = base
        self.minors = {(): np.ones(S, dtype=np.int64)}
        for I in combinations(range(k), H):
            self.minors[I] = tc._det_int(self.P[:, list(I), :]) % p
        self._trcache = {}

    def trace_word(self, w):
        p = self.p
        if w not in self._trcache:
            M = self.X[:, w[0]]
            for a in w[1:]:
                M = np.matmul(M, self.X[:, a]) % p
            self._trcache[w] = np.trace(M, axis1=1, axis2=2) % p
        return self._trcache[w]

    def T(self, rho):
        v = np.ones(self.S, dtype=np.int64)
        for c in tc.cycles(rho):
            m = min(range(len(c)), key=lambda i: c[i:] + c[:i])
            w = tuple(c[m:] + c[:m])
            v = v * self.trace_word(w) % self.p
        return v

    def derived(self):
        p = self.p
        Xs, Ps, sg = [], [], []
        for i in range(self.k):
            for j in range(i + 1, self.k):
                rest = [a for a in range(self.k) if a not in (i, j)]
                A, B = self.X[:, i], self.X[:, j]
                C = (np.matmul(A, B) - np.matmul(B, A)) % p
                Xs.append(np.concatenate([C[:, None], self.X[:, rest]], axis=1))
                Ps.append(np.concatenate([(self.P[:, i] + self.P[:, j])[:, None], self.P[:, rest]], axis=1))
                sg.append(np.full(self.S, (-1) ** (i + j)))
        X = np.stack(Xs, axis=1).reshape(self.S * len(Xs), self.k - 1, self.N, self.N)
        P = np.stack(Ps, axis=1).reshape(self.S * len(Ps), self.k - 1, H)
        sg = np.stack(sg, axis=1).reshape(-1)
        return Samples(self.k - 1, self.N, X.shape[0], None, p, base=(X, P)), sg


FPF = {}


def fpf_perms(k):
    if k not in FPF:
        FPF[k] = [r for r in itertools.permutations(range(k)) if all(r[i] != i for i in range(k))]
    return FPF[k]


def evaluate(om, smp):
    p = smp.p
    out = np.zeros(smp.S, dtype=np.int64)
    for rho in fpf_perms(om.k):
        lam, sig0 = tc.conjugator(rho)
        P = om.data.get(lam)
        if not P:
            continue
        Q = tc.poly_pullback(P, sig0, H)
        if not Q:
            continue
        c = np.zeros(smp.S, dtype=np.int64)
        for (I, J), v in Q.items():
            c = (c + cl.fmod(v, p) * (smp.minors[I] * smp.minors[J] % p)) % p
        out = (out + tc.sgn(sig0) * c % p * smp.T(rho)) % p
    return out % p


def evaluate_d(om, smp, der):
    dsmp, sg = der
    p = smp.p
    vals = evaluate(om, dsmp)
    npair = smp.k * (smp.k - 1) // 2
    return (vals * sg % p).reshape(smp.S, npair).sum(axis=1) % p


def theta_cochain(N):
    o = None
    for shape in cl.SHAPES:
        om = tc.Cochain(8, H)
        for perm, w in col.colour_perm_dict(shape, N).items():
            om.add_term(perm, {(I, J): e for I, J, e in cl.DTH[shape]}, cl.SIGMA * w)
        om = om.scaled(cl.KC[shape] / cl.AUT[shape])
        o = om if o is None else o.plus(om)
    return o


def c7_generators():
    subs = list(combinations(range(6), 4))
    gens = []
    for lam in tc.fpf_types(7):
        for I, J in combinations_with_replacement(subs, 2):
            g = tc.Cochain(7, H)
            g.add_term(tc.canonical(lam), {(I, J): 1}, 1)
            if g.data:
                gens.append(g)
    return gens


def trace_cochain(succ, coef=1):
    """alt([0123][4567] T_succ) for a permutation succ of 8 letters."""
    om = tc.Cochain(8, H)
    om.add_term(tuple(succ), P8, coef)
    return om


REPS = {'kkkk': (1, 0, 3, 2, 5, 4, 7, 6), 't44': (1, 2, 3, 0, 5, 6, 7, 4), 'x': (4, 5, 6, 7, 0, 1, 2, 3),
        't4_22': (1, 2, 3, 0, 5, 4, 7, 6)}


def brackets(N, sl):
    T5, T23 = tc.sym_trace_dict((5,)), tc.sym_trace_dict((2, 3))
    Tmix = {k: T5.get(k, 0) + T23.get(k, 0) for k in set(T5) | set(T23)}
    return {'Q55': tc.half_bracket_sym(T5, H, 120, N, sl=sl),
            'Q2323': tc.half_bracket_sym(T23, H, 120, N, sl=sl),
            'Qmix': tc.half_bracket_sym(Tmix, H, 120, N, sl=sl)}


def rr(vals0, vals1):
    """rational reconstruction from residues at PRIMES[0], PRIMES[1]."""
    return [ratrec(*crt_pair(int(a), PRIMES[0], int(b), PRIMES[1])) for a, b in zip(vals0, vals1)]
