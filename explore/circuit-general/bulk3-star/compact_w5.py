"""Compute or replay complete W5-route tensors in exact integer arithmetic."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import groupby
import json
from math import factorial, prod
from operator import itemgetter
from resource import getrusage, RUSAGE_SELF
from types import SimpleNamespace

from flint import fmpz_mpoly_ctx
from solve import HERE, ROWS, W5, STARS, CurrentRelations, encoded, check
from transport import Graph, WheelReduction
from bulk3_periods import current_minor
from htk.treeflow import tree_flow
from htk.series import series_chains
from minor import SparseEngine
from case243 import eliminate, consume


def original_digest(poly):
    """Reproduce polynomial_record without the full Python list of monomials."""
    digest = sha256(b'[')
    previous = None
    for j in reversed(range(len(poly))):
        p = tuple(map(int,poly.monomial(j)))
        if previous is not None:
            check(previous < p, 'Expected descending FLINT lexicographic order')
            digest.update(b',')
        previous = p
        digest.update(json.dumps([p,str(poly.coefficient(j))],separators=(',',':')).encode())
    digest.update(b']')
    return {'terms':len(poly),'sha256':digest.hexdigest()}


class CompactWheel(SparseEngine):
    def __init__(self,record):
        i = record['index']
        self.max_terms = 2000000
        check(i in W5 and STARS[i]==(0,6), 'Only the two-star W5 routes are supported')
        row = ROWS[i]
        check(row==record['original'] and row['S0']==[8,9,10,11], 'Unexpected census row')
        check(record['star_order']==[0,6], 'Wrong route')
        check(all(not ({0,6}<=set(e)) and not (set(e)&{0,6} and max(e)>=8)
                  for e in row['edges']), 'Centers must be nonadjacent and source-free')
        self.G = Graph(row['nv'],row['edges'])
        self.tree = tuple(record['cycle_tree'])
        self.C = self.G.cycle_matrix(self.tree)
        frame = [[0,0,0] for _ in range(8)]+[[1,0,0],[0,1,0],[0,0,1],[-1,-1,-1]]
        self.flow = [[int(x) for x in r] for r in tree_flow(self.G,frame,self.tree)]
        self._chains = series_chains(self.G)
        self.edges = tuple(tuple(sorted((ch.vertices[0],ch.vertices[-1]))) for ch in self._chains)
        expected = {(0,1),(0,2),(0,3),(1,2),(1,4),(2,5),(3,4),(3,6),(4,7),(5,6),(5,7),(6,7)}
        check(len(self.edges)==12 and set(self.edges)==expected, 'Unsupported cubic core')
        # These two unchanged edges lead the exponent order throughout the transfer.
        lead = (self.edges.index((1,4)),self.edges.index((2,5)))
        self.order = lead + tuple(j for j in range(12) if j not in lead)
        self.restore = itemgetter(*(self.order.index(j) for j in range(12)))
        self.context = fmpz_mpoly_ctx.get(tuple('R%d'%j for j in self.order))
        self.lengths = self.restore(self.context.gens())
        proxy = SimpleNamespace(n=5,N=16,C=self.C)
        raw = current_minor.numerator(proxy,frame,self.flow,determinant=self._determinant)
        check(original_digest(raw)==record['original_numerator'], 'Wrong full original numerator')
        self.prepare_moments(raw)
        del raw
        self.prepare_matrix()

    def prepare_moments(self,raw):
        # The scalar integral plus at most four independent segment moments.
        long = [j for j,ch in enumerate(self._chains) if len(ch.edges)>1]
        self.denominator = factorial(8)**len(long)
        slots = [(j,e) for j in long for e in self._chains[j].edges[:-1]]
        check(len(slots)==4,'Expected four eliminated bivalent sources')
        fact = [factorial(n) for n in range(9)]
        collected = {}
        for k in range(len(raw)):
            p = tuple(map(int,raw.monomial(k)))
            alpha = tuple(sum(p[e]+1 for e in ch.edges) for ch in self._chains)
            check(0<min(alpha) and max(alpha)<8,'Unexpected bare chain weight')
            key = bytes(alpha[j]-1 for j in self.order)
            weight = int(raw.coefficient(k))
            for j in long:
                weight *= (fact[8]//fact[alpha[j]-1])*prod(fact[p[e]] for e in self._chains[j].edges)
            values = collected.setdefault(key,[0]*5)
            values[0] += weight
            for r,(j,e) in enumerate(slots,1):
                first,rem = divmod(weight*(p[e]+1),alpha[j])
                check(not rem,'Missing moment divisor')
                values[r] += first
        def polynomial(r):
            return self.context.from_dict({tuple(p):v[r] for p,v in collected.items() if v[r]})
        self.base = polynomial(0)
        self.moments = {e:polynomial(r) for r,(_,e) in enumerate(slots,1)}

    def prepare_matrix(self):
        columns = []
        for ch in self._chains:
            oriented = {tuple(sign*self.C[r][e] for r in range(5))
                        for e,sign in zip(ch.edges,ch.signs)}
            check(len(oriented)==1,'Cycle is not constant along a chain')
            columns.append(oriented.pop())
        self.columns = columns
        matrix = [[sum(c[r]*c[s]*x for c,x in zip(columns,self.lengths))
                   for s in range(5)] for r in range(5)]
        self.U = self._determinant(matrix,self.context)
        adj = [[None]*5 for _ in range(5)]
        for r in range(5):
            for s in range(r,5):
                minor = [[matrix[i][j] for j in range(5) if j!=r] for i in range(5) if i!=s]
                adj[r][s] = adj[s][r] = (-1)**(r+s)*self._determinant(minor,self.context)
        for r in range(5):
            for s in range(5):
                check(sum(matrix[r][j]*adj[j][s] for j in range(5))==(self.U if r==s else 0),
                      'Adjugate identity failed')
        self.adj = adj

    def current(self,edge,component):
        # Combine the common bare part before multiplying the large polynomials.
        coefficients = {None:self.flow[edge][component]*self.U}
        left = [sum(self.C[r][edge]*self.adj[r][s] for r in range(5)) for s in range(5)]
        for ch,c,x in zip(self._chains,self.columns,self.lengths):
            flow = [sign*self.flow[e][component] for e,sign in zip(ch.edges,ch.signs)]
            if not any(flow):
                continue
            factor = x*sum(t*y for t,y in zip(c,left))
            coefficients[None] -= flow[-1]*factor
            for e,v in zip(ch.edges[:-1],flow[:-1]):
                if v!=flow[-1]:
                    coefficients[e] = (flow[-1]-v)*factor
        return sum(f*(self.base if e is None else self.moments[e])
                   for e,f in coefficients.items() if f)

    def integrate(self,poly,q):
        def stream():
            for k in range(len(poly)):
                p = bytes(int(t)+1 for t in poly.monomial(k))
                check(sum(p)==5*q and max(p)<q,'Wrong projective degree or edge power')
                yield p[:2],bytes(self.restore(p)),int(poly.coefficient(k))

        totals = [Counter(),Counter()]
        exponents = [Counter(),Counter()]
        combined = Counter()
        seen = set()
        for prefix,items in groupby(stream(),key=itemgetter(0)):
            check(prefix not in seen,'A partition is not contiguous')
            seen.add(prefix)
            edges = self.edges
            denominator = self.denominator
            values = ((p,x) for _,p,x in items)
            for step,center in enumerate((0,6)):
                edges,result,denominator,record = eliminate(edges,values,center,q,denominator,
                                                           parallel=True)
                exponents[step].update(record.pop('perimeter_exponents'))
                del record['vertex']
                totals[step].update(record)
                values = consume(result)
            wheel = WheelReduction(edges)
            check(wheel.core=='W5' and not wheel.moves, 'Unsupported terminal graph')
            channels = wheel.integrate(((p,Fraction(x,denominator)) for p,x in values),q)
            combined.update(channels)
        steps = [dict(vertex=v,**counts,perimeter_exponents=dict(sorted(hist.items())))
                 for v,counts,hist in zip((0,6),totals,exponents)]
        answer = {'1' if w==0 else 'z%d'%w:c for w,c in combined.items() if c}
        return answer,steps


def solve_compact(record):
    obj = CompactWheel(record)
    relations = CurrentRelations(record['original'])
    receipts = []
    def evaluate(poly,q,index=None):
        print('index',index,'input',len(poly),flush=True)
        value,steps = obj.integrate(poly,q)
        receipts.append(dict(index=index,pole=q,steps=steps,value=encoded(value)))
        print('index',index,'final',steps[-1]['merged'],'peak KiB',
              getrusage(RUSAGE_SELF).ru_maxrss,flush=True)
        return value
    bare = evaluate(obj.base,8)
    check(encoded(bare)==record['bare_coefficient'] and receipts[0]==record['scalar_sums'][0],
          'Changed bare answer or transfer data')
    independent = {j:evaluate(obj.current(*divmod(j,3)),9,j) for j in relations.free}
    values = relations.reconstruct(bare,independent)
    relations.check(bare,values)
    return dict(record,scalar_sums=receipts,
                first_current_coefficients=[[encoded(v) for v in edge] for edge in values],
                relation_count=len(relations.rows),relation_rank=relations.rank)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('index',type=int,choices=W5)
    parser.add_argument('--write',action='store_true')
    args = parser.parse_args()
    path = HERE/f'graph_{args.index:03}.json'
    record = json.loads(path.read_text())
    check(record['index']==args.index,'Unexpected graph file')
    answer = solve_compact(record)
    if 'first_current_coefficients' in record:
        check(record==answer,'The complete current record differs')
    elif args.write:
        temporary = path.with_suffix('.compact.tmp')
        temporary.write_text(json.dumps(answer,indent=2)+'\n')
        temporary.replace(path)
    else:
        print(json.dumps(answer))
    print('complete',args.index,flush=True)


if __name__=='__main__':
    main()
