"""Sparse exact reductions with multiple auxiliary pairs and the spectator divergence.

A block is keyed by h, n=a+b and d. At h=1 positive blocks, the spectator
can change independently of n, so n and d must both participate in the key.
"""

from collections import Counter, defaultdict
from blocks import (
    DB,
    Elimination,
    Flow,
    adjust,
    canon,
    check,
    exterior,
    factor,
    fits,
    indices,
    keys,
    lift,
    options,
    order,
    pairs,
    perm,
    phase,
    rows,
    signblock,
    sparse_add,
    transmit,
    update,
    valid,
)


def priority(negative, n, d, pooled, first):
    if negative:
        return (1, phase(True, n))
    value = (sum(i * i for i in d), phase(False, n), -sum(i * i for i in n))
    if not pooled:
        return (0, *value)
    c = exterior(n, d)
    rho = tuple(sorted(range(4), key=lambda i: (n[i], c[i])))
    active = (perm(n, rho), perm(d, indices(rho))) in first
    return (0, int(active), tuple(-i for i in sorted(c)), *value)


def expansion(solver):
    """Coordinates of each pivot modulo the original h=1 identities.

    Only used to find a combination. Every h=1 row is restored and checked
    at the end of the solve, including all of its terminal contributions.
    """
    if not hasattr(solver, "free"):
        free = {}
        for p, (_, _, _, lower) in reversed(solver.pivots):
            dst = {}
            for x, w in lower.items():
                for y, v in free.get(x, {x: 1}).items():
                    sparse_add(dst, y, -w * v)
            free[p] = dst
        solver.free = free
    return solver.free


def spectator(n, d):
    """Divergence in T along T-A_j, with anchor l at infinity."""
    c = exterior(n, d)

    def slot(i, j):
        return pairs.index(tuple(sorted((i, j))))

    for a, b in keys(False, 1, n):
        if 0 in a + b or not valid(a, b, c, d, 1):
            continue
        for j, l in pairs:
            equation = {}
            sparse_add(equation, d, c[l] - c[j])
            dp = adjust(d, slot(j, l), 1)
            for i, ci in enumerate(c):
                if i in (j, l) or not ci:
                    continue
                sparse_add(equation, adjust(dp, slot(j, i)), ci)
                sparse_add(equation, adjust(dp, slot(l, i)), -ci)
            if all(valid(a, b, exterior(n, dx), dx, 1) for dx in equation):
                yield a, b, equation


def inverse_spectator(n, d):
    """Spectator equations containing the given powers at any position."""

    def shift(start, j, l, i, step):
        first = pairs.index(tuple(sorted((j, l))))
        second = pairs.index(tuple(sorted((j, i))))
        return adjust(adjust(start, first, step), second, -step)

    for j, l in pairs:
        starts = {d: None}
        for i in range(4):
            if i not in (j, l):
                starts[shift(d, j, l, i, -1)] = None
                starts[shift(d, l, j, i, -1)] = None
        for start in starts:
            c = exterior(n, start)
            if max(c) >= 8 or max(start) >= 8:
                continue
            eq = {}
            sparse_add(eq, start, c[l] - c[j])
            for i, ci in enumerate(c):
                if i in (j, l) or not ci:
                    continue
                sparse_add(eq, shift(start, j, l, i, 1), ci)
                sparse_add(eq, shift(start, l, j, i, 1), -ci)
            if d not in eq:
                continue
            for a, b in keys(False, 1, n):
                if 0 in a + b or not valid(a, b, c, start, 1):
                    continue
                if all(valid(a, b, exterior(n, dx), dx, 1) for dx in eq):
                    yield a, b, eq


def transfer(n, d, rhs, candidates, rank, spectator_rows=None):
    """Combine the h=2 rows for all candidate pairs in one exact solve."""
    target = (n, d)
    stage = rank(False, n, d)
    raw = []
    solvers = {}
    variables = set()

    def insert(row, out, key, a, b, w, tag):
        # Off-stage terms go to the queue. On-stage terms retain their full
        # (n,d) keys. T-divergence shifts d at fixed n, unlike the h=2 rows.
        if tag is None:
            out.append((a, b, key, 1, w))
            return
        out.append((a, b, key, 0, w))
        if key not in solvers:
            solvers[key] = factor(False, 1, *key)
        p = canon(False, a, b)
        for x, m in expansion(solvers[key][1]).get(p, {p: 1}).items():
            sparse_add(row, (tag, key, x), m * w)

    for k in candidates:
        aux = (update(n, k, -1), adjust(d, k, 1))
        sums, outer = aux
        daughter = [(update(sums, i, 1), adjust(outer, i)) for i in range(6)]
        # Single-pair solves keep the pair order. In the pooled solve the
        # same block shares one column across distinct auxiliary choices.
        labels = [
            (
                None
                if rank(False, *key) < stage
                else (
                    6
                    if key == target
                    else i if len(candidates) == 1 and not spectator_rows else 1
                )
            )
            for i, key in enumerate(daughter)
        ]
        for conn, terms, limits in rows(False, 2, sums, True)[1]:
            if not fits(limits, outer):
                continue
            row = {(-1, aux, p): w for p, w in conn.items()}
            out = []
            for a, b, j, w in terms:
                if j < 0:
                    out.append((a, b, aux, 2, w))
                else:
                    insert(
                        row,
                        out,
                        daughter[j],
                        a,
                        b,
                        w,
                        None if 0 in a + b else labels[j],
                    )
            if row:
                variables.update(row)
                raw.append((row, out, conn, aux))
    if spectator_rows:
        for a, b, eq in spectator_rows(n, d):
            row = {}
            out = []
            for dx, w in eq.items():
                tag = None if rank(False, n, dx) < stage else 6 if dx == d else 1
                insert(row, out, (n, dx), a, b, w, tag)
            if row:
                variables.update(row)
                raw.append((row, out, {}, None))
    demand = {(6, target, x): v for x, v in rhs.items()}
    if not set(demand) <= variables:
        return
    raw.sort(key=lambda r: len(r[0]))
    reduced = Elimination([r[0] for r in raw], len(variables))
    residual, weights = reduced.solve(demand)
    if residual:
        return
    # Return to the uncondensed equations. Every auxiliary interior must
    # cancel. Every active daughter has an independent rational check.
    answer = {}
    h2 = {}
    work = defaultdict(dict)
    work[target] = dict(rhs)
    for i, v in weights.items():
        _, out, conn, aux = raw[i]
        for x, w in conn.items():
            sparse_add(h2, (aux, x), -v * w)
        for a, b, key, g, w in out:
            if g:
                sparse_add(answer, (a, b, key[1], g), -v * w)
            else:
                sparse_add(work[key], canon(False, a, b), -v * w)
    check(not h2, "Open auxiliary")
    for key, r in work.items():
        active, solver, _ = solvers[key]
        rem, comb = solver.solve(r)
        check(not rem, "Open daughter")
        for (u, v, p), w in transmit(active, comb).items():
            sparse_add(answer, (u, v, adjust(key[1], p), int(p < 0)), w)
    return answer


def route(key, rem, pooled, rank, extra_rows=spectator):
    neg, h, n, d = key
    if neg:
        attempts, ans = lift(key, rem)
        return ans, "signed"
    _, parent = DB.get((False, n), (-1, None))
    candidates = list(options(False, n, d))
    single = sorted(
        candidates,
        key=lambda k: (
            d[k],
            order(False, update(n, k, -1)) != parent,
            sum(n[i] for i in pairs[k]),
        ),
    )
    for it, k in enumerate(single):
        ans = transfer(n, d, rem, [k], rank)
        if ans is not None:
            return ans, f"single_{it+1}"
    if pooled:
        candidates.sort(key=lambda k: d[k])
        for extra in (None, extra_rows):
            ans = transfer(n, d, rem, candidates, rank, extra)
            if ans is not None:
                return ans, "spectator" if extra else "pooled"
    return None, "remaining"


def sweep(source, mode, log, *, accumulator=None):
    pooled = mode != "single"
    first = set()
    extra_rows = inverse_spectator if mode == "inverse" else spectator
    if mode in ("promoted", "inverse"):
        for z in source:
            neg, h, n, d = signblock(*z)[0]
            first.add((n, d))
    pending = defaultdict(lambda: defaultdict(dict))
    final = {} if accumulator is None else accumulator
    failed = {}
    counts = Counter()

    def rank(negative, n, d):
        return priority(negative, n, d, pooled, first)

    def push(z, w):
        check(valid(*z), z)
        a, b, c, d, h = z
        if h == 0 or 0 in a + b:
            sparse_add(final, z, w)
            return
        key, tag, p = signblock(*z)
        neg, g, n, dd = key
        level = rank(neg, n, dd)
        check(g == 1 and level < stage, (g, level, stage))
        sparse_add(pending[level][key], p, w)

    stage = (2,)
    for z, w in source.items():
        if w:
            push(z, w)
    while pending:
        stage = max(pending)
        jobs = pending.pop(stage)
        for key, rhs in jobs.items():
            if not rhs:
                continue
            neg, h, n, d = key
            c = exterior(n, d)
            active, solver, _ = factor(*key)
            rem, comb = solver.solve(rhs)
            for (u, v, j), w in transmit(active, comb).items():
                push((u, v, c, adjust(d, j), int(j < 0)), w)
            if not rem:
                continue
            out, method = route(key, rem, pooled, rank, extra_rows)
            counts[method] += 1
            if out is None:
                for a, w in rem.items():
                    b = tuple(x - y for x, y in zip(n, a))
                    sparse_add(failed, (a, b, c, d, 1), w)
                continue
            for (a, b, dd, g), w in out.items():
                cc = exterior(tuple(i + j for i, j in zip(a, b)), dd)
                check(method == "spectator" or cc == c, "Spectator mismatch")
                push((a, b, cc, dd, g), w)
    log.append(
        dict(mode=mode, steps=dict(counts), terminal=len(final), residual=len(failed))
    )
    return final, failed


def batches(source, proof):
    """Stream each terminal batch separately. Different batches may overlap."""
    flow = Flow()
    flow.load(source)
    flow.high()
    proof["reduction"] = flow.log
    proof["cascade"] = []
    yield from ((z, w) for z, w in flow.final.items() if w)
    flow.final.clear()
    remaining = flow.stuck
    for mode in ("single", "pooled", "promoted", "inverse"):
        if not remaining:
            break
        final, remaining = sweep(remaining, mode, proof["cascade"])
        yield from final.items()
        final.clear()
    check(not remaining, ("Unresolved systems", len(remaining)))
