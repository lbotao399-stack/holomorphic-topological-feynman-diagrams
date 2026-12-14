"""Original bulk3 bare periods on the remaining V8_1 source placements."""
from argparse import ArgumentParser
from fractions import Fraction
from math import factorial, prod
from pathlib import Path
import json

from direct import certify, digest, finish, scalar
from routes import ROWS, SKEL, TARGETS, align, build, certify as check_trees, reductions
import multiply
import paired


UNIT = 'paired_unit'
SKEL[UNIT] = SKEL['V7_2'] + ((0,5),)


def routes():
    found = {}
    for i, r in build()['routes'].items():
        if r['core'] != 'V8_1' or not r['bare_gap']:
            continue
        for t in ('Z5', 'V7_2', 'V7_0', UNIT):
            for c,e in reductions(ROWS[i]):
                slots = align(e, SKEL[t], t==UNIT)
                if slots is None:
                    continue
                assert r['bare_gap']
                found[i] = dict(core=t, centers=c, edges=e, target_slot=slots,
                                trees=check_trees(e,SKEL[t],t==UNIT,slots))
                break
            if i in found:
                break
    assert len(found) == 116
    found[163] = build()["routes"][163]
    assert found[163]["core"]=="V8_1"
    return found


def extended():
    return {i:r for i,r in build()['routes'].items()
            if r['core'] in ('V8_2','V8_3') and r['bare_gap'] and i not in (236,286,288,307)}


def stream(i, *, joined=False):
    """Read the integral linear minor one term at a time, in ascending lex order."""
    from math import lcm
    from hashlib import sha256
    from types import SimpleNamespace
    from flint import fmpq, fmpq_mpoly_ctx
    from transport import Graph, candidate_trees
    from minor import SparseEngine
    from bulk3_periods import current_minor, tree_flow, brute
    from path_minor import JoinedEngine, IntegratedEngine
    integrated = i in INTEGRATED
    cls = IntegratedEngine if integrated else JoinedEngine if joined else SparseEngine
    obj = cls.__new__(cls)
    obj.max_terms = 5000000
    obj.suffix = 10 if i == 175 or integrated else 5
    obj.budget = 4800000
    obj.G = g = Graph(12, ROWS[i]['edges'])
    obj._chains = obj._core = obj._permutations = None
    obj._chain_data()
    src = [[0]*3 for _ in range(8)]+[[1,0,0],[0,1,0],[0,0,1],[-1]*3]
    totals = i in TOTALS
    times = None
    if totals:
        from flint import fmpz_mpoly_ctx
        times = list(fmpz_mpoly_ctx.get(tuple(f't{j}' for j in range(16))).gens())
        if integrated:
            obj.shares = tuple(x.edges[1] for x in obj._chains if len(x.edges)>1)
            assert len(obj.shares)==4
        for chain in obj._chains:
            if len(chain.edges)>1:
                a,b = chain.edges
                if integrated:
                    times[b] *= times[a]
                times[a] -= times[b]
    for _,tree in candidate_trees(g,src):
        proxy = SimpleNamespace(n=5,N=16,C=g.cycle_matrix(tree))
        flow = [[int(x) for x in r] for r in tree_flow(g,src,tree)]
        try:
            num = current_minor.numerator(proxy,src,flow,determinant=obj._determinant,edge_times=times)
            break
        except OverflowError:
            continue
    else:
        if not joined and cls is not JoinedEngine:
            return stream(i,joined=True)
        raise ArithmeticError('No minor expansion succeeded')
    obj.tree = tree
    obj.density_checks = []
    for offset in (1,3):
        pt = [Fraction(e+offset+1,e+1) for e in range(16)]
        scale = lcm(*(p.denominator for p in pt))
        U = brute.symanzik_U(g,pt)
        expected = brute.density(g,pt,src).rational() * U**8
        sample = [int(p*scale) for p in pt]
        if totals:
            for chain in obj._chains:
                if len(chain.edges)>1:
                    a,b = chain.edges
                    sample[a] += sample[b]
        if integrated:
            # A fresh integer determinant at the unintegrated point.
            from flint import fmpz_mat
            def evaluate(matrix,context):
                x = [int(p*scale) for p in pt]
                return context.constant(fmpz_mat([[v(*x) if v else 0 for v in r]
                                                  for r in matrix]).det())
            n = current_minor.numerator(proxy,src,flow,determinant=evaluate)
            value = Fraction(int(n(*sample)),scale**24)
        else:
            value = Fraction(int(num(*sample)),scale**24)
        assert value == expected
        obj.density_checks.append(dict(resistances=list(map(str,pt)),U=str(U),
                                       complete_numerator=str(value)))
    rev = sha256(b'[')
    assert num.total_degree()==24
    ctx = fmpq_mpoly_ctx.get(tuple('R%d' % j for j in range(12)))
    data = {}
    fact = [factorial(j) for j in range(8)]
    chains = [tuple(x.edges) for x in obj._chains]
    divided = [(j,ch) for j,ch in enumerate(chains) if len(ch)>1]
    den = fact[7]**len(divided)
    if integrated:
        den = factorial(9)**len(divided)
    for j in reversed(range(len(num))):
        p = tuple(map(int,num.monomial(j)))
        c = int(num.coefficient(j))
        if j<len(num)-1:
            rev.update(b',')
        rev.update(('[[%s],"%d"]' % (','.join(map(str,p)),c)).encode())
        b = [p[x[0]] for x in chains]
        for k,ch in divided:
            if integrated:
                assert p[ch[1]]==0
                b[k] += 1
                assert b[k]<7
                continue
            b[k] = sum(p[e]+1 for e in ch)-1
            assert b[k]<7
            if totals:
                c *= fact[7]//(p[ch[1]]+1)
            else:
                c *= (fact[7]//fact[b[k]])*prod(fact[p[e]] for e in ch)
        key = bytes(b)
        data[key] = data.get(key,0) + c
    rev.update(b']')
    original = dict(terms=len(num),sha256=rev.hexdigest())
    if integrated:
        original["integrated_scale"] = den
    if totals:
        original["total_segment_pairs"] = [ch for _,ch in divided]
    del num
    return obj, ctx.from_dict({tuple(k):fmpq(v,den) for k,v in data.items() if v}), original


INTEGRATED = {202,203,354,392,396,398,405}
TOTALS = {175,210} | INTEGRATED
JOINED = {98,100,101,103,105,107,108,124,131,133,159,160,163,175} | TOTALS


def prepare(i,route):
    t = route['core']
    TARGETS.setdefault(t,(t,t==UNIT,SKEL[t]))
    obj,poly,original = stream(i,joined=i in JOINED)
    rec, steps = scalar(obj,route,poly,8)
    rec['terms'].sort()
    return dict(index=i, route=route, tree=obj.tree, density_checks=obj.density_checks,
                original=original, series_terms=len(poly), steps=steps,
                scalar_terms=len(rec['terms']), scalar_sha256=digest(rec)),rec


def paired_unit(rec):
    # The unit edge contributes only its gamma factor. No power is dropped
    # in testing convergence, including subsets meeting both fixed vertices.
    from collections import Counter
    q = rec['q']
    ids,reflected = paired.layout(SKEL['V7_2'])
    assert not reflected and ids==(5,4,6,0,1,8,7,9,2,3,10)
    tests = list(multiply.cuts(SKEL[UNIT]))
    weights = Counter()
    for p,c in rec['terms']:
        assert len(p)==12 and sum(p)==6*q and 0<min(p)<=max(p)<q
        beta = [q-a for a in p]
        assert all(sum(beta[j] for j in js)<q*r for js,r in tests)
        b = tuple(beta[j] for j in ids+(11,))
        a,h = sorted((paired.shape(q,b[:5]),paired.shape(q,b[5:10])))
        scale = prod(factorial(q-x-1 if j in (0,1,2,5,6,7) else x-1)
                     for j,x in enumerate(b))
        weights[a,h,b[10]] += c*scale
    return paired.rows(*paired.sum_products(q,False,{k:v for k,v in weights.items() if v},
                                            rec['denominator']))


def complete(row,rec,archive):
    module = multiply if rec['target'] in ('Z5','V7_3') else paired
    # Only V7_3 needs the tangential integration at the diagonal.
    if rec['target']=='dual_path':
        import sys
        sys.path.insert(0,str(Path(__file__).resolve().parent/'path-end'))
        import endpoint
        plane = endpoint.from_record(rec)
    elif rec['target']==UNIT:
        plane = list(paired_unit(rec))
    else:
        plane = list(module.from_record(rec))
    save(archive / ('%d.plane.json' % row['index']),plane)
    result = finish(plane,67 if rec['target']=='V7_3' else 66,{})
    assert result['diagonal_terms']==0
    row.update(result)
    return row


def checks(rows):
    keys = {'1','z3','z5','z3*z3','z7'}
    values = []
    for row in rows:
        assert row['channels'].keys() <= keys
        values.append({k:Fraction(v) for k,v in row['channels'].items()})
    return certify(values)


def save(path,data):
    tmp = path.with_suffix('.tmp')
    tmp.write_text(json.dumps(data,separators=(',',':'))+'\n')
    tmp.replace(path)


def run(i,route,archive):
    out = archive / f'{i}.json'
    src = archive / f'{i}.scalar.json'
    if out.exists():
        return json.loads(out.read_text())
    if src.exists():
        row, rec = json.loads(src.read_text())
        assert row['index']==i and row['scalar_sha256']==digest(rec)
        assert digest(row['route'])==digest(route)
    else:
        row, rec = prepare(i,route)
        save(src,[row,rec])
    print(i,rec['target'],row['scalar_terms'],flush=True)
    row = complete(row,rec,archive)
    print(i,row['channels'],flush=True)
    save(out,row)
    return row


if __name__=='__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('archive',type=Path)
    parser.add_argument('indices',type=int,nargs='*')
    parser.add_argument('--other',action='store_true')
    args = parser.parse_args()
    args.archive.mkdir(parents=True,exist_ok=True)
    table = extended() if args.other else routes()
    for i in args.indices or sorted(table):
        # Reserve each checkpoint while several workers share an archive.
        from fcntl import LOCK_EX, flock
        with (args.archive / f'{i}.lock').open('a') as lock:
            flock(lock,LOCK_EX)
            run(i,table[i],args.archive)
