"""Exact sixth-order four-loop series-parallel contacts at the original input.

Every original order-two vertex and every distinct pair of order-one vertices
is integrated before its full physical color and the input alternation.
"""
from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from itertools import combinations, permutations
from math import factorial, prod
from pathlib import Path
import argparse
import json
import sys
from flint import fmpq, fmpq_mpoly_ctx

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
sys.path.insert(0,str(ROOT/'deepen/o3/code'))
import ribbon
sys.path.insert(0,str(ROOT/'explore/ht-families/verify'))
import vcore
CTX=fmpq_mpoly_ctx.get(('a','b','u','v','x','y','s','t','ma','na','mb','nb'))
a,b,u,v,x,y,s,t,ma,na,mb,nb=CTX.gens()
P=((1,0),(0,1),(1,1),(-2,-2))
GRAPHS=json.loads((ROOT/'deepen/o3/higher_orders/four-loop-graphs.json').read_text())[:3]
COLORS=json.loads((HERE.parent/'census/four_loop_quadratic_colors.json').read_text())[:3]
PAIRS=list(combinations(range(10),2))


def add(left,right):return tuple(p+q for p,q in zip(left,right))
def mul(scalar,vector):return tuple(scalar*p for p in vector)
def cross(left,right):return left[0]*right[1]-left[1]*right[0]
def fraction(value):return F(int(value.numerator),int(value.denominator))


def currents(index,sources):
    chains=GRAPHS[index]['chains'];arms=[]
    for endpoints,share,frac,right,m,n in [((1,2),u,x,s,ma,na),((4,5),v,y,t,mb,nb)]:
        paths=[chain if endpoints==(1,2) else chain[::-1] for chain in chains if (chain[0],chain[-1])==endpoints]
        shape=tuple(len(chain)-1 for chain in paths)
        parts=([1],[1-m,m-n,n]) if shape==(1,3) else ([1-m,m],[1-n,n])
        moments=[];charges=[]
        for chain,shares in zip(paths,parts):
            cumulative=(0,0);moment=(CTX.constant(0),CTX.constant(0))
            for j,weight in enumerate(shares):
                moment=add(moment,mul(weight,cumulative))
                if j<len(shares)-1:cumulative=add(cumulative,sources[chain[j+1]-6])
            moments.append(moment);charges.append(cumulative)
        total=add(*charges);mean=add(*moments)
        offset=add(mul(frac,mean),mul(right,total))
        arms.append((paths,shape,share,mean,moments,total,offset))
    voltage=add(arms[0][-1],arms[1][-1])
    flows={}
    for arm,conductance,outside in zip(arms,(a,b),((0,1,2,3),(0,5,4,3))):
        paths,shape,share,mean,moments,total,offset=arm
        first=add(mul(conductance,voltage),mul(-1,offset))
        flows[outside[0],outside[1]]=first
        flows[outside[2],outside[3]]=add(first,total)
        for chain,part,moment in zip(paths,(share,1-share),moments):
            current=add(mul(part,add(first,mean)),mul(-1,moment))
            for j,(start,end) in enumerate(zip(chain,chain[1:])):
                flows[start,end]=current
                if j<len(chain)-2:current=add(current,sources[end-6])
    flows[0,3]=mul(1-a-b,voltage)
    edges=[edge for chain in chains for edge in zip(chain,chain[1:])]
    oriented=[flows[edge] if edge in flows else mul(-1,flows[edge[::-1]]) for edge in edges]
    marks=[]
    for vertex,slots in enumerate(ribbon.local_orders(10,edges,list(range(6,10)))):
        incoming=[]
        for half in slots:
            incoming.append(sources[vertex-6] if half[0]=='x' else mul(1 if half[2] else -1,oriented[half[1]]))
        assert all(q==0 for q in add(add(incoming[0],incoming[1]),incoming[2]))
        marks.append(cross(incoming[0],incoming[1]))
    return oriented,marks,[arm[1] for arm in arms]


@cache
def rising(start,count):return prod((start+j for j in range(count)),start=F(1))


def beta_ratio(left,right,alpha,beta):
    return rising(alpha,left)*rising(beta,right)/rising(alpha+beta,left+right)


@cache
def moment(shapes,powers):
    ia,ib,iu,iv,ix,iy,is_,it,im,in_,iM,iN=powers
    value=F(4,35)*factorial(ia)*factorial(ib)/rising(F(9,2),ia+ib)
    value*=rising(F(1,2),iu)/factorial(iu)*rising(F(1,2),iv)/factorial(iv)
    for first,second in ((ix,is_),(iy,it)):
        value*=F(4,15)*rising(F(3,2),first)*factorial(second)/rising(F(7,2),first+second)
    for shape,first,second in zip(shapes,(im,iM),(in_,iN)):
        value*=F(1,(second+1)*(first+second+2)) if shape==(1,3) else F(1,(first+1)*(second+1))
    return value


@cache
def independent_moment(shapes,powers):
    # Resolve a=s,b=(1-s)r; x=s',t=(1-s')r'; n=m*r''.
    ia,ib,iu,iv,ix,iy,is_,it,im,in_,iM,iN=powers
    value=F(4,35)*beta_ratio(ia,ib,F(1),F(7,2))*beta_ratio(ib,0,F(1),F(5,2))
    value*=beta_ratio(iu,0,F(1,2),F(1,2))*beta_ratio(iv,0,F(1,2),F(1,2))
    for first,second in ((ix,is_),(iy,it)):
        value*=F(4,15)*beta_ratio(first,second,F(3,2),F(2))*F(1,second+1)
    for shape,first,second in zip(shapes,(im,iM),(in_,iN)):
        if shape==(1,3):value*=F(1,2)*beta_ratio(first+second,0,F(2),F(1))*F(1,second+1)
        else:value*=F(1,first+1)*F(1,second+1)
    return value


MOMENTS=set()
def integrate(polynomial,shapes):
    result=F(0)
    for powers,c in polynomial.to_dict().items():
        powers=tuple(map(int,powers));key=(tuple(shapes),powers);MOMENTS.add(key)
        value=moment(*key)
        assert value==independent_moment(*key)
        result+=fraction(c)*value
    return result


def color_value(tensor,perm):
    result={}
    for row in tensor:
        if ribbon.canon_tau([tuple(perm[i] for i in word) for word in row['trace']])==((0,1,2,3),):
            for rank,value in row['rank_coefficients']:result[rank]=result.get(rank,0)+value*ribbon.perm_sign(perm)
    return {rank:c for rank,c in result.items() if c}


def chart_times(index,at):
    aa,bb,uu,vv,xx,yy,ss,tt,mm,nn,MM,NN=at
    chains=GRAPHS[index]['chains'];times={}
    for endpoints,conductance,share,frac,right,m,n,outside in [((1,2),aa,uu,xx,ss,mm,nn,(0,1,2,3)),((4,5),bb,vv,yy,tt,MM,NN,(0,5,4,3))]:
        paths=[chain if endpoints==(1,2) else chain[::-1] for chain in chains if (chain[0],chain[-1])==endpoints]
        shapes=tuple(len(chain)-1 for chain in paths)
        parts=([1],[1-m,m-n,n]) if shapes==(1,3) else ([1-m,m],[1-n,n])
        times[frozenset(outside[:2])]=(1-frac-right)/conductance
        times[frozenset(outside[2:])]=right/conductance
        for chain,shares,weight in zip(paths,parts,(share,1-share)):
            for edge,split in zip(zip(chain,chain[1:]),shares):times[frozenset(edge)]=split*frac/(conductance*weight)
    times[frozenset((0,3))]=1/(1-aa-bb)
    edges=[edge for chain in chains for edge in zip(chain,chain[1:])]
    return edges,[times[frozenset(edge)] for edge in edges]


def original_geometry_checks():
    samples=[(tuple(F(a,b) for a,b in [(1,4),(1,5),(1,3),(2,5),(2,7),(3,8),(1,9),(1,11),(3,4),(1,4),(4,5),(2,5)]),P),
             (tuple(F(a,b) for a,b in [(2,5),(1,3),(2,7),(3,5),(1,5),(3,10),(2,9),(1,7),(2,3),(1,3),(5,6),(2,7)]),((1,2),(2,-1),(0,1),(-3,-2)))]
    checked=0
    for index in range(3):
        for at,sources in samples:
            original,marks,shapes=currents(index,sources)
            edges,times=chart_times(index,at)
            net=vcore.Net(10,edges);cycles=net.cycle_basis()
            density,U,reference=vcore.density_slice(net,cycles,times,[(0,0)]*6+list(sources[:3]))
            values=[fmpq(q.numerator,q.denominator) for q in at]
            for actual,wanted in zip(original,reference):
                assert tuple(fraction(poly(*values)) for poly in actual)==tuple(wanted),(index,actual,wanted)
                checked+=1
    return checked


def calculate():
    geometry=original_geometry_checks()
    print('PASS all original series-parallel current coordinates',geometry*2,flush=True)
    out=[]
    for index,(graph,color) in enumerate(zip(GRAPHS,COLORS)):
        print('integrating original graph',index,flush=True)
        tensors=[color['bare']]*10+[row['tensor'] for row in color['two_order_one']]
        raw=[];totals=[defaultdict(F) for _ in range(55)];bare_total=defaultdict(F)
        for perm in permutations(range(4)):
            sources=[P[j] for j in perm]
            _,marks,shapes=currents(index,sources)
            ua=u*u if shapes[0]==(1,3) else -u*(1-u)
            ub=v*v if shapes[1]==(1,3) else -v*(1-v)
            density=(-1 if index==0 else 1)*3*ua*ub/4*(ma-na)*(mb-nb)*cross(*sources[:2])**2*cross(*sources[2:])**2
            bare=integrate(density,shapes)
            for rank,c in color_value(color['bare'],perm).items():bare_total[rank]+=bare*c/graph['aut']
            polys=[mark**2 for mark in marks]+[marks[i]*marks[j] for i,j in PAIRS]
            values=[integrate(density*poly,shapes) for poly in polys]
            for total,tensor,value in zip(totals,tensors,values):
                for rank,c in color_value(tensor,perm).items():total[rank]+=value*c/graph['aut']
            raw.append({'permutation':list(perm),'bare':str(bare),'all_55_geometric_integrals_divided_by_pi_squared':list(map(str,values))})
        order_two=defaultdict(F);pair=defaultdict(F)
        for total in totals[:10]:
            for rank,c in total.items():order_two[rank]+=c
        for total in totals[10:]:
            for rank,c in total.items():pair[rank]+=c
        combined=defaultdict(F)
        for rank,c in order_two.items():combined[rank]-=c/2;combined[rank+2]-=3*c/20
        for rank,c in pair.items():combined[rank+2]-=c/4
        clean=lambda data:{str(rank):str(c) for rank,c in sorted(data.items()) if c}
        row={'graph':index,'shapes':shapes,'automorphism_order':graph['aut'],'source_permutations':raw,'bare_regression':clean(bare_total),'one_order_two':{'by_vertex':[clean(q) for q in totals[:10]],'total':clean(order_two)},'two_order_one':{'by_vertex_pair':[{'vertices':list(p),'coefficients':clean(q)} for p,q in zip(PAIRS,totals[10:])],'total':clean(pair)},'complete_contribution_divided_by_epsilon_pi_nu_cubed':clean(combined)}
        assert row['bare_regression']==({'4':'1/10500'} if index==0 else {})
        out.append(row)
        print('graph',index,'one order two',row['one_order_two']['total'],'two order one',row['two_order_one']['total'],'combined',row['complete_contribution_divided_by_epsilon_pi_nu_cubed'],flush=True)
    total=defaultdict(F)
    for graph in out:
        for rank,value in graph['complete_contribution_divided_by_epsilon_pi_nu_cubed'].items():total[int(rank)]+=F(value)
    paths=(Path(__file__),HERE.parent/'census/four_loop_quadratic_colors.json',ROOT/'deepen/o3/higher_orders/four-loop-graphs.json',ROOT/'deepen/o3/code/ribbon.py',ROOT/'explore/ht-families/verify/vcore.py')
    return {'pass':True,'scope':'All 165 original sixth-order four-loop series-parallel placements at the original full determining input. Other four-loop cores and every six-loop scalar remain unintegrated.','original_graphs':3,'original_vertex_placements':165,'all_external_permutations_per_graph':24,'geometric_integrals':3960,'original_grounded_current_coordinates':geometry*2,'distinct_exact_beta_moments':len(MOMENTS),'all_beta_moments_checked_by_independent_sequential_integrals':True,'graphs':out,'total_divided_by_epsilon_pi_nu_cubed':clean(total),'input_sha256':{str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in paths}}


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--write',action='store_true');args=parser.parse_args()
    data=calculate();content=json.dumps(data,indent=2,sort_keys=True)+'\n';path=HERE/'values.json'
    if args.write:path.write_text(content)
    else:assert path.read_text()==content
    print('PASS complete original series-parallel sector',data['total_divided_by_epsilon_pi_nu_cubed'],flush=True)

if __name__=='__main__':main()
