"""All tight cubic four-input graphs reducing by series and parallel moves to K4."""
from argparse import ArgumentParser
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import prod
from pathlib import Path
import json
import sys

import networkx as nx
from flint import fmpq_mat, fmpz_mat

HERE = Path(__file__).resolve().parent
K4 = tuple(combinations(range(4),2))
MARKS = {3:(3,5),4:(1,5),5:(1,4),6:(3,3)}
OLD_TERMINALS = {False:(3,4,5,6,2,7,8,1,0,9),True:(2,5,6,7,8,1,0,9,3,4)}


def require(test,reason):
    if not test:
        raise ArithmeticError(reason)


def cases(loops):
    if not isinstance(loops,int) or loops<4 or loops%2:
        raise ValueError('Use an even loop count at least four.')
    for first in (False,True):
        for index in MARKS:
            yield index,loops-3,0,first,False
    for n in range(1,(loops-2)//2):
        for first,second in product((False,True),repeat=2):
            yield 55,loops-3-n,n,first,second


def orientation(index,k,n,split1,split2):
    """Cycle sign times radial-first projective sign in canonical order."""
    if not (k>n>=0 and (k+n)%2==1 and (
            (index in MARKS and not n and not split2) or (index==55 and n))):
        raise ValueError('Invalid arm depths, placement or split.')
    return -1 if n else 1


def chart(index,k,n,split1,split2,times,triples,tails):
    """Directed edges, resistances, chosen cycle entries, absolute Jacobian and metric factor."""
    orientation(index,k,n,split1,split2)
    if len(times)!=6 or times[-1]!=1 or len(triples)!=k+n or len(tails)!=4:
        raise ValueError('Chart size or final gauge.')
    edges,lengths,local,chords = [],[],[],[]
    volumes,metrics = [],[]
    base = 4+2*(k+n)

    def emit(a,b,length):
        edges.append((a,b))
        lengths.append(length)

    def path(a,b,length,slots):
        fractions = [1]+[tails[j] for j in slots]+[0]
        vertices = [a]+[base+j for j in slots]+[b]
        for j,(v,w) in enumerate(zip(vertices,vertices[1:])):
            emit(v,w,length*(fractions[j]-fractions[j+1]))
        volumes.extend([length]*len(slots))

    def arm(a,d,length,start,depth,position,split):
        for j in range(start,start+depth):
            x,s,u = triples[j]
            b,c = 4+2*j,5+2*j
            emit(a,b,length*(1-x-s))
            emit(c,d,length*s)
            middle = length*x
            left,right = middle/u,middle/(1-u)
            volumes.append(length*length*left/u/(1-u)/(1-u))
            metrics.append(left+right)
            local.append(len(edges))
            if j+1==start+depth:
                path(b,c,left,[position] if split else [])
                path(b,c,right,[position+1] if split else [position,position+1])
            else:
                emit(b,c,left)
                a,d,length = b,c,right

    for e,((a,b),t) in enumerate(zip(K4,times)):
        if e>=3:
            chords.append(len(edges))
        if e==2:
            arm(a if n else b,b if n else a,t,0,k,0,split1)
        elif e==3 and n:
            arm(b,a,t,k,n,2,split2)
        else:
            path(a,b,t,[2+j for j,slot in enumerate(MARKS.get(index,())) if slot==e])
    require(len(edges)==3*(k+n+3)+1 and len(local)==k+n,'Chart dimensions')
    return edges,lengths,local+chords,prod(volumes),prod(metrics)


def sample(k,n):
    return ((2,3,5,7,11,1),
            tuple((F(1,3+j),F(1,4+j),F(2,5+j)) for j in range(k+n)),
            (F(4,5),F(2,5),F(3,4),F(1,3)))


def graph(index,k,n,split1,split2):
    """Return the original ordered and directed edges, including all four bivalent vertices."""
    return chart(index,k,n,split1,split2,*sample(k,n))[0]


class Jet:
    """Exact value and derivatives in the projective chart."""
    def __init__(self,value,gradient):
        self.value,self.gradient = F(value),gradient

    def __add__(self,other):
        if isinstance(other,Jet):
            return Jet(self.value+other.value,tuple(a+b for a,b in zip(self.gradient,other.gradient)))
        return Jet(self.value+other,self.gradient)

    __radd__ = __add__

    def __neg__(self):
        return Jet(-self.value,tuple(-x for x in self.gradient))

    def __sub__(self,other):
        return self+(-other)

    def __rsub__(self,other):
        return -self+other

    def __mul__(self,other):
        if isinstance(other,Jet):
            return Jet(self.value*other.value,tuple(a*other.value+b*self.value
                       for a,b in zip(self.gradient,other.gradient)))
        return Jet(self.value*other,tuple(x*other for x in self.gradient))

    __rmul__ = __mul__

    def __truediv__(self,other):
        y = 1/other.value
        return self*Jet(y,tuple(-x*y*y for x in other.gradient))


def signs(args):
    _,k,n,_,_ = args
    times,triples,tails = sample(k,n)
    point = times[:5]+sum(triples,())+tails
    jets = tuple(Jet(x,tuple(F(j==i) for j in range(len(point)))) for i,x in enumerate(point))
    blocks = tuple(jets[j:j+3] for j in range(5,len(point)-4,3))
    edges,lengths,selectors,volume,_ = chart(*args,jets[:5]+(1,),blocks,jets[-4:])
    lengths = [x if isinstance(x,Jet) else Jet(x,(0,)*len(point)) for x in lengths]
    jac = fmpq_mat([[str(x.value),*map(str,x.gradient)] for x in lengths]).det()
    volume = volume.value if isinstance(volume,Jet) else volume
    require(abs(F(str(jac)))==volume and volume>0,'Radial Jacobian')
    grounded = [[int(a==v)-int(b==v) for a,b in edges] for v in range(2*(k+n)+7)]
    selected = [[int(e==j) for e in range(len(edges))] for j in selectors]
    sigma = int(fmpz_mat(grounded+selected).det())
    require(abs(sigma)==1,'Integral current slots')
    sign = 1 if jac>0 else -1
    require(sigma*sign==orientation(*args),('Orientation',args,sigma,sign))
    return sigma,sign


def stabilizers():
    """Exhaust ordinary placements up to the exact stabilizer of edge 03."""
    from itertools import combinations_with_replacement
    group = [tuple(K4.index(tuple(sorted((p[a],p[b])))) for a,b in K4)
             for p in permutations(range(4)) if {p[0],p[3]}=={0,3}]
    def orbit(marks):
        return {tuple(sorted(p[j] for j in marks)) for p in group}
    choices = list(combinations_with_replacement((0,1,3,4,5),2))
    valid = [t for t in choices if not set(K4[2]).intersection(*(K4[j] for j in t))]
    orbits = {i:orbit(t) for i,t in MARKS.items()}
    require(sorted(t for cells in orbits.values() for t in cells)==sorted(valid),'Placements')
    require([j for j,e in enumerate(K4) if set(e).isdisjoint(K4[2])]==[3],'Opposite edge')
    return {**{i:len(group)//len(cells) for i,cells in orbits.items()},55:len(group)}


def reduces_to_k4(edges):
    adjacency = {v:set() for e in edges for v in e}
    for a,b in edges:
        adjacency[a].add(b)
        adjacency[b].add(a)
    while True:
        vertex = next((v for v,path in adjacency.items() if len(path)==2),None)
        if vertex is None:
            return len(adjacency)==4 and all(len(row)==3 for row in adjacency.values())
        a,b = adjacency.pop(vertex)
        adjacency[a].remove(vertex)
        adjacency[b].remove(vertex)
        adjacency[a].add(b)
        adjacency[b].add(a)


def census(loops):
    path = HERE.parents[1]/'census'/f'graphs_{2*loops-2}.json'
    graphs = json.loads(path.read_text())
    found = {}
    for i,g in enumerate(graphs):
        edges = [(a,b) for p in g['chains'] for a,b in zip(p,p[1:])]
        if reduces_to_k4(edges):
            found[i] = (nx.Graph(edges),g['aut'])
    return len(graphs),found


def tight(g):
    """Every violating set contains an internal edge. Force that edge to lie on the source side."""
    h = nx.Graph()
    h.add_edges_from(g.edges,capacity=1)
    h.add_edges_from((('sink',v) for v,d in g.degree() if d==2),capacity=1)
    for a,b in g.edges:
        h.add_edges_from([('source',a),('source',b)],capacity=5)
        require(nx.minimum_cut_value(h,'source','sink')==4,'Induced bound')
        h.remove_node('source')


def original_four(args,edges):
    """Transport complete source polynomials through every isomorphism to the four-loop archive."""
    import sympy as sp
    folder = HERE.parents[4]/'deepen/o3/higher_orders'
    tables = json.loads((folder/'four-loop-graphs.json').read_text())
    old = json.loads((folder/'four_loop_reduction/kernels/core03.json').read_text())
    new = json.loads((HERE/'values.json').read_text())['4']
    record, = (r for r in new if tuple(r['case'])==args)
    y,z = sp.symbols('y z')
    sources = [(1,0),(0,1),(-z,y),(z-1,-y-1)]
    def det(a,b):
        return a[0]*b[1]-a[1]*b[0]
    matches = []
    for idx,table in enumerate(old['graphs'],old['start']):
        other = [(a,b) for p in tables[idx]['chains'] for a,b in zip(p,p[1:])]
        matcher = nx.isomorphism.GraphMatcher(nx.Graph(edges),nx.Graph(other))
        for h in matcher.isomorphisms_iter():
            p = [h[j] for j in range(10)]
            inversions = sum(a>b for a,b in combinations(p,2))
            flips = sum((h[a],h[b]) not in other for a,b in edges)
            sign = (-1)**(inversions+flips)
            a,b,c,d = (sources[h[j]-6] for j in range(6,10))
            for channel in (0,1):
                before = sum(sp.Rational(pair[channel])*y**u*z**v
                             for (t,u,v),pair in zip(old['powers'],table,strict=True))
                after = sum(sp.Rational(pair[channel])*det(a,b)**(4-u-v)*det(d,c)**u*det(a,c)**v
                            for u,v,*pair in record['polynomial'])
                require(sp.expand(before-sign*after)==0,'Four-loop determinant polynomial')
            matches.append(idx)
    require(len(set(matches))==1,'Four-loop transport')
    return matches[0],len(matches)


def original_six(args,old_index):
    if str(HERE.parent) not in sys.path:
        sys.path.insert(0,str(HERE.parent))
    import original
    _,k,n,_,_ = args
    relabel = OLD_TERMINALS[bool(n)]+tuple(range(10,14))
    point = sample(k,n)
    edges,lengths,_,J,H = chart(*args,*point)
    old_edges,old_lengths,old_J,old_H = original.chart(old_index,*point)
    mapped = [(relabel[a],relabel[b]) for a,b in edges]
    require(J==old_J and H==old_H and
            {frozenset(e):t for e,t in zip(mapped,lengths)}==
            {frozenset(e):t for e,t in zip(old_edges,old_lengths)},'Transported chart')
    change = original.parity(relabel)*(-1)**sum(e not in old_edges for e in mapped)
    require(change==orientation(*args),'Signed transport')
    sources = original.EXAMPLES[1][-1]
    c,U = original.density(edges,lengths,sources)
    old,V = original.density(old_edges,old_lengths,sources)
    require(c!=0 and U==V and c==change*old,'Original oriented six-loop density')
    return [str(c*J),str(U)]


def calculate(loops):
    stabilizer = stabilizers()
    archive = {}
    if loops in (4,6):
        total,archive = census(loops)
    graphs,rows = [],[]
    for args in cases(loops):
        index,k,n,split1,split2 = args
        edges = graph(*args)
        g = nx.Graph(edges)
        require(len(g)==2*loops+2 and len(g.edges)==3*loops+1 and
                sorted(d for _,d in g.degree())==[2]*4+[3]*(2*loops-2),'Graph size')
        require(reduces_to_k4(edges),'Terminal reduction')
        tight(g)
        require(not any(nx.is_isomorphic(g,h) for h in graphs),'Repeated class')
        graphs.append(g)
        aut = sum(1 for _ in nx.isomorphism.GraphMatcher(g,g).isomorphisms_iter())
        require(aut==stabilizer[index]*2**(split1+split2),'Automorphism group')
        cycle,radial = signs(args)
        row = dict(parameters=args,aut=aut,cycle=cycle,radial=radial,
                   orientation=cycle*radial,edges=edges)
        if loops in (4,6):
            j = index+(2*split1+split2 if n else 4*split1)
            h,size = archive.pop(j)
            require(size==aut and nx.is_isomorphic(g,h),'Census correspondence')
            row['census_index'] = j
            if loops==4:
                legacy,count = original_four(args,edges)
                require(count==aut,'Four-loop isomorphisms')
                row['four_loop_kernel_index'] = legacy
                row['signed_polynomial_transports'] = count
            if loops==6:
                row['signed_density_and_metric'] = original_six(args,j)
        rows.append(row)
    require(not archive and len(rows)==2*loops,'Complete list')
    result = dict(loops=loops,graphs=len(rows),min_cuts=(3*loops+1)*len(rows),
                  pairwise_nonisomorphic=len(rows)*(len(rows)-1)//2)
    if loops in (4,6):
        result['full_census_scanned'] = total
    result['records'] = rows
    return result


if __name__=='__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--loops',type=int,help='Print an independent census at this even depth.')
    parser.add_argument('--write',action='store_true')
    options = parser.parse_args()
    if options.loops is not None:
        print(json.dumps(calculate(options.loops),indent=2))
    else:
        output = [calculate(depth) for depth in (4,6,8,10)]
        target = HERE/'classification.json'
        def section(row):
            header = json.dumps({k:v for k,v in row.items() if k!='records'})[:-1]
            body = ',\n'.join('    '+json.dumps(r) for r in row['records'])
            return '  '+header+', "records": [\n'+body+'\n  ]}'
        text = '[\n'+',\n'.join(map(section,output))+'\n]\n'
        if options.write:
            target.write_text(text)
        else:
            require(text==target.read_text(),'Classification archive')
        print(json.dumps([{k:v for k,v in row.items() if k!='records'} for row in output],indent=2))
