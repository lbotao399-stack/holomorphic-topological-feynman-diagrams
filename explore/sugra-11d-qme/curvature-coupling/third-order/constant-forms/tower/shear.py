"""Direct polynomial and exterior verification of the stabilized shear obstruction."""
import json
import sympy as s

p, q, r1, r2, r3 = xyz = s.symbols("p q r1 r2 r3")
r = r1, r2, r3
f = s.Function("f")(p, q)
dp, dq, *dr = [s.eye(5)[:, i] for i in range(5)]
omega = dp * dq.T - dq * dp.T


def d(a):
    j = a.jacobian(xyz)
    return j.T - j


def vector_action(v, w):
    return w.jacobian(xyz) * v - v.jacobian(xyz) * w


def form_action(v, F):
    return d(F.T * v)  # Cartan on closed forms


def planar(f):
    return f.diff(q) * dp - f.diff(p) * dq


def dual(F):
    return s.Matrix([0, 0, F[3, 4], F[4, 2], F[2, 3]])


def cyclic():
    for i in range(3):
        yield i, (i+1) % 3, (i+2) % 3


def check():
    X = planar(f)
    S = [p*b for b in dr]
    forms, vectors = [], []
    for i, j, k in cyclic():
        forms.append(-d(f.diff(q) * (r[j]*dr[k] - r[k]*dr[j])/2))
        V = r[i] * (p*f.diff(q, q)*dp - (2*f.diff(q)+p*f.diff(p, q))*dq)
        V += r[i]**2 * f.diff(q, q)*dr[i]/2
        assert s.expand(V.jacobian(xyz).trace()) == 0
        vectors.append(V)
    for i, j, k in cyclic():
        assert vector_action(S[i], X) == dual(forms[i])
        h = form_action(S[i], forms[j]) - form_action(S[j], forms[i])
        assert (h + d(omega.T*vectors[k])).applyfunc(s.expand).is_zero_matrix
    term = 3*planar(p**2*f.diff(q))
    out = sum((vector_action(a, b) for a, b in zip(S, vectors)), s.zeros(5, 1))
    assert (out-term).applyfunc(s.expand).is_zero_matrix
    return list(map(str, out))


def top(degree):
    word = [(a, n-a) for n in range(1, degree+1) for a in range(n+1)]
    result = []
    for j, (a, b) in enumerate(word):
        if not b:
            continue
        new = a+2, b-1
        if new not in word:
            # New degree is greater than all old degrees, move output to end.
            assert a+b == degree
            result.append([[a, b], list(new), 3*b*(-1)**(len(word)-j-1)])
    assert len(result) == degree
    return dict(length=len(word), replacements=result)


if __name__ == '__main__':
    print(json.dumps(dict(obstruction=check(), words=[top(3), top(4)]), indent=2))
