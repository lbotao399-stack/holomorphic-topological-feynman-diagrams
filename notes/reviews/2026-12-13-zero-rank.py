"""Independent exact checks of rank-zero colors, tree coefficients and signed sums."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
from itertools import permutations, product
from math import factorial
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parents[2]
SIX = ROOT/'explore/five-d-cs-costello/order-six'
BASE = 2**40


@cache
def word(w,e,f):
    """Actual ordinary traces. Use N E11 - I in both diagonal slots."""
    # First two dimensions, with the remaining equal diagonal entries separate.
    a,b,c,d = 1,0,0,1
    rest = 1
    for slot in w:
        if slot==e:
            a,b,c,d = 0,a,0,c
            rest = 0
        elif slot==f:
            a,b,c,d = b,0,d,0
            rest = 0
        else:
            a,b,c,d = a*(BASE-1),-b,c*(BASE-1),-d
            rest *= -1
    return a+d+(BASE-2)*rest


@cache
def theta(lengths,odd):
    """Trace faces of the two theta shapes, allowing every scalar edge term."""
    edges = []
    nxt = 1
    for length in lengths:
        path = [0]+list(range(nxt,nxt+length-1))+[5]
        edges.extend(zip(path,path[1:]))
        nxt += length-1
    flags = [[],[0],[1],[2],[3],[]]
    for i,(u,v) in enumerate(edges):
        flags[u].append(4+2*i)
        flags[v].append(5+2*i)
    # Sign of the shuffle from consecutive edge slots to consecutive vertex slots.
    flat = sum(flags,[])
    parity = sum(x>y for i,x in enumerate(flat) for y in flat[i+1:])
    table = Counter()
    for flips in product(range(2),repeat=6):
        neg = parity+sum(x for i,x in enumerate(flips) if i not in odd)
        turn = list(range(18))
        for i,(x,y,z) in enumerate(flags):
            if flips[i]:
                y,z = z,y
            turn[x],turn[y],turn[z] = y,z,x
        # A scalar on an edge adjacent to a commutator is identically zero.
        choices = [i for i,(u,v) in enumerate(edges) if u in odd and v in odd]
        for signs in product(range(2),repeat=len(choices)):
            pair = list(range(18))
            omit = {i for i,v in zip(choices,signs) if v}
            for i in range(7):
                if i not in omit:
                    a = 4+2*i
                    pair[a],pair[a+1] = a+1,a
            seen = set()
            words = []
            exponent = -len(omit)
            for first in range(18):
                if first in seen:
                    continue
                w = []
                k = first
                while k not in seen:
                    seen.add(k)
                    if k<4:
                        w.append(k)
                    k = turn[pair[k]]
                if w:
                    words.append(tuple(w))
                else:
                    exponent += 1
            table[tuple(words),exponent] += (-1)**(neg+len(omit))
    return tuple((w,t,x) for (w,t),x in table.items() if x)


def check_colors():
    hit,nonempty = Counter(),Counter()
    minima = {}
    checksum = sha256()
    worst = 0

    def check(rows,k,name):
        nonlocal worst
        # J was multiplied by N twice. A further factor N^4 covers any
        # negative rank powers before collecting, shifted back on decoding.
        assert all(4+k+t>=0 for _,t,_ in rows)
        bound = 16*sum(abs(x) for _,_,x in rows)
        worst = max(worst,bound)
        assert 2*bound<BASE
        chunks = defaultdict(int)
        for words,t,x in rows:
            chunks[words] += x*BASE**(4+k+t)
        for e,f in permutations(range(4),2):
            value = 0
            for words,x in chunks.items():
                for w in words:
                    x *= word(w,e,f)
                value += x
            terms = []
            power = -6
            while value:
                value,digit = divmod(value+BASE//2,BASE)
                digit -= BASE//2
                assert abs(digit)<=bound
                if digit:
                    assert power>0
                    terms.append((power,digit))
                power += 1
            hit[name] += 1
            if terms:
                nonempty[name] += 1
                minima[name] = min(minima.get(name,100),terms[0][0])
            checksum.update((str(terms)+'\n').encode())

    def rows(raw):
        return [(tuple(map(tuple,r['trace'])),p,x) for r in raw
                for p,x in r['rank_coefficients']]

    six = json.loads((SIX/'census/six_loop_colors.json').read_text())
    four = json.loads((SIX/'census/four_loop_quadratic_colors.json').read_text())
    for g in six:
        check(rows(g['bare']),0,'six_bare')
    for g in four:
        for key,k in [('one_order_two',0),('two_order_one',2)]:
            for p in g[key]:
                check(rows(p['tensor']),k,'four_'+key)
    for lengths in ((1,3,3),(2,2,3)):
        for degrees in product(range(5),repeat=6):
            if sum(degrees)==4:
                odd = tuple(i for i,k in enumerate(degrees) if k%2)
                check(theta(lengths,odd),len(odd),'two_theta')
    return dict(checks=hit,nonempty=nonempty,minimum_surviving_power=minima,
                labelled_checks=2*sum(hit.values()),normalized_sha256=checksum.hexdigest()),worst


@cache
def pairing(rank,u,v):
    """The four matrix inputs with the diagonal correction, at positive integer rank."""
    import sympy as s
    J = s.diag(1,*([0]*(rank-1)))-s.eye(rank)/rank
    E = s.zeros(rank)
    E[0,1] = 1
    ext = [J,J,E,E.T]
    def output(i,j,degree,determinant):
        A,B = ext[i],ext[j]
        if degree%2:
            # Use t=-2 b x; the odd bracket carries -N/2 in this variable.
            p = -rank*(A*B+B*A)/2+s.trace(A*B)*s.eye(rank)
        else:
            p = A*B-B*A
        return determinant**degree*p
    ans = []
    for i,j,k,left,right,sign in [(1,2,3,1,1,1),(2,1,3,1,1,-1),(3,1,2,-2,0,1)]:
        ans.append(Q(sign*s.trace(output(0,i,u,left)*output(j,k,v,right))))
    return ans


def tree():
    def ordinary(u,v):
        samples = [sum(pairing(n,u,v)) for n in range(2,7)]
        a,b,c,d,e = samples
        assert d==3*c-3*b+a and e==3*d-3*c+b
        return 6*a-8*b+3*c

    t = [Q(1),Q(1)]
    for degree in range(2,13):
        differential = -ordinary(degree,0)-ordinary(0,degree)
        assert differential==2**degree-2
        rhs = sum(ordinary(i,degree-i)*t[i]*t[degree-i] for i in range(1,degree))
        t.append(rhs/differential)
        assert t[-1]==Q(1,factorial(degree))
    signed = [(-1)**(n//2)*v for n,v in enumerate(t)]
    return [str(x) for x in signed]


def archive():
    import sympy as s
    N,P = s.symbols('N pi2')
    def read(name):
        return json.loads((SIX/name).read_text())
    def expr(x):
        return s.sympify(x,locals={'N':N,'pi2':P})
    def marked(filename,weights):
        data = read(filename)['total']
        assert data.keys()==weights.keys()
        return s.expand(sum(expr(data[k]['detector'])*v for k,v in weights.items())).subs(N,0)
    # Conversion of the first two nontrivial coefficients in the Wick dictionary.
    c2 = Q(10,1280)*(-64)
    s3 = Q(5,1920)*(-64)
    a2 = -N**2/4
    # Cyclic input, after division by a single factor of a at odd orders.
    four_two = marked('degree_2.json',{'1+1':a2,'2':c2})
    c4 = Q(-4*c2**2+four_two-Q(172,945))/16
    five_two = marked('../order-five/known_terms.json',{'3':s3,'2+1':c2,'1+1+1':a2})
    fifth = read('../order-five/assembly.json')
    assert min(map(int,fifth['four_loop_total_divided_by_pi_squared']))==2
    s5 = Q(14*c4-4*c2*s3+five_two)/30
    assert s5==expr(fifth['i5_divided_by_a_epsilon_pi_nu_squared']).subs(N,0)
    six_two = marked('degree_4.json',{'1+1+1+1':a2**2,'2+1+1':a2*c2,
                       '2+2':c2**2,'3+1':a2*s3,'4':c4})
    tree_six = -20*c2*c4
    assert tree_six+six_two==64*expr(
        fifth['order_six_tree_plus_theta_detector_divided_by_64_epsilon_pi_nu_cubed']).subs(N,0)
    fourth = read('quadratic/assembly.json')['before_vertex_couplings']
    assert min(map(int,fourth['pair']))>=0
    four_loop_six = c2*sum(Q(c)*P**j for j,c in enumerate(fourth['square']['0']))
    bare = s.expand(-Q(64,720)-six_two-tree_six-four_loop_six)
    removed = read('links/repeated.json')['finite_channels']['0']
    pending = [-Q(1,720)-Q(removed[0])]+[-Q(v) for v in removed[1:]]
    # Positive series pi=6 asin(1/2), successive ratios strictly below 1/4.
    lo,term = Q(0),Q(3)
    for k in range(40):
        lo += term
        term *= Q((2*k+1)**2,8*(k+1)*(2*k+3))
    hi = lo + Q(4,3)*term
    assert pending[1]>0>pending[2]
    x = pending[0]+pending[1]*lo**2+pending[2]*hi**4
    y = pending[0]+pending[1]*hi**2+pending[2]*lo**4
    assert x>0 and int(x*10**20)==int(y*10**20)
    return dict(normalized=list(map(str,[1,1,c2,s3,c4,s5])),
                two_loops=list(map(str,[four_two,five_two,six_two])),
                six_tree=str(tree_six),six_four_loops=str(four_loop_six),
                cyclic_bare=[str(bare.coeff(P,j)) for j in (0,1)],
                pending=list(map(str,pending)),floor_pending_times_10_to_20=int(x*10**20))


def main():
    saved = json.loads((SIX/'zero-rank/zero.json').read_text())
    colors,bound = check_colors()
    assert colors==saved['colors']
    t = tree()
    earlier = archive()
    assert earlier['normalized']==t[:6] and t[:7]==saved['tree']['normalized_through_six']
    assert earlier['pending']==saved['consequences']['normalized_pending']
    assert earlier['cyclic_bare']==saved['consequences']['entire_bare_before_dividing_by_64']
    print(json.dumps(dict(color_checks=colors,coefficient_bound=bound,base=BASE,
                          signed_tree=t,archive=earlier),indent=2,sort_keys=True))


if __name__=='__main__':
    main()
