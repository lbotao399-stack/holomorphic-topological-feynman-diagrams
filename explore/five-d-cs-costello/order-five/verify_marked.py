"""Independent original half-edge and geometry controls for the fifth-order calculation."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations,permutations,product
from math import prod
from pathlib import Path
import argparse,gzip,hashlib,importlib.util,json,sys

from marked_inputs import *
from reconstruct_marked import direct_fibre,unintegrated_density,NORMALIZER
from chain_moments import vcore
from flint import fmpq


def face_colours(red):
    edges=[edge for chain in red.chains for edge in zip(chain,chain[1:])]
    ext=list(range(6,10))
    ordered=[('x',v) for v in ext]+[('e',e,s) for e in range(13) for s in (0,1)]
    ids={h:i for i,h in enumerate(ordered)}
    local=[]
    for v in range(10):
        row=[('x',v)] if v in ext else []
        row += [('e',e,s) for e,edge in enumerate(edges) for s in (0,1) if edge[s]==v]
        local.append([ids[h] for h in row])
    orientation=parity([i for row in local for i in row])
    pairing=list(range(30))
    for e in range(13):pairing[4+2*e],pairing[5+2*e]=5+2*e,4+2*e
    outputs=[defaultdict(lambda:defaultdict(F)) for _ in range(10)]
    for bits in range(1<<10):
        cyclic=list(range(30))
        for v,row in enumerate(local):
            if bits>>v&1:row=(row[0],row[2],row[1])
            for i in range(3):cyclic[row[i]]=row[(i+1)%3]
        boundary=[cyclic[pairing[i]] for i in range(30)]
        unseen=set(range(30));faces=[];power=0
        while unseen:
            start=min(unseen);word=[];i=start
            while i in unseen:
                unseen.remove(i)
                if i<4:word.append(i)
                i=boundary[i]
            assert i==start
            if word:faces.append(tuple(word))
            else:power+=1
        word=ribbon.canon_tau(faces)
        sign=orientation*(-1)**bits.bit_count()
        for v in range(10):outputs[v][word][power]+=sign*(-1 if bits>>v&1 else 1)
    return [{w:{k:c for k,c in powers.items() if c} for w,powers in words.items() if any(powers.values())} for words in outputs]


def color_check(indices):
    total=0
    for index in indices:
        red=Reduction(graphs[index])
        edges=[e for c in red.chains for e in zip(c,c[1:])]
        actual=face_colours(red)
        for v in range(10):
            expected=ribbon.colour_weight(10,edges,list(range(6,10)),{v:'d'})
            assert actual[v]==expected,(index,v,actual[v],expected)
            total+=1
    return total


def fraction(value):
    return F(int(value.numerator),int(value.denominator))


def geometry_check(indices):
    sources=((2,1),(1,4),(-2,3),(-1,-8))
    resistances=(2,3,5,7,11,13,17,19,23)
    splits=[F(i+1,19) for i in range(4)]
    evaluation=[fmpq(q.numerator,q.denominator) for q in splits]
    checked=0
    for index in indices:
        red=Reduction(graphs[index])
        times=[]
        for e,group in enumerate(red.groups):
            shares=[splits[i] for i in group]
            times.extend(resistances[e]*q for q in [1-sum(shares)]+shares)
        actual,U,currents=vcore.density_slice(red.net,red.expanded_cycles,times,[(0,0)]*6+list(sources[:3]))
        polynomial,factor,U2=unintegrated_density(red,resistances,sources)
        jacobian=prod(resistances[e]**len(group) for e,group in enumerate(red.groups))
        assert U==U2 and fraction(polynomial(*evaluation))*factor==actual*jacobian,index
        marks,U3=mark_polynomials(red,sources,resistances)
        assert U==U3
        edges=[edge for chain in red.chains for edge in zip(chain,chain[1:])]
        for vertex,slots in enumerate(ribbon.local_orders(10,edges,list(range(6,10)))):
            incoming=[]
            for half in slots:
                if half[0]=='x':incoming.append(sources[vertex-6])
                else:
                    sign=1 if half[2] else -1
                    incoming.append(tuple(sign*q for q in currents[half[1]]))
            assert tuple(map(sum,zip(*incoming)))==(0,0),(index,vertex,incoming)
            determinant=incoming[0][0]*incoming[1][1]-incoming[0][1]*incoming[1][0]
            assert fraction(marks[vertex](*evaluation))==determinant,(index,vertex)
            checked+=1
    return checked


def planar_check():
    # Independently differentiated disk phase: on this cyclic external
    # momentum assignment the planar first derivative is one. Multiplying
    # the archived bare numerator by U puts it over the new U^(13/2).
    comparisons=0
    for index in range(50):
        red=Reduction(graphs[index])
        old=json.loads((ROOT/'deepen/o3/higher_orders/four_loop_reduction/reconstruct_cyclic'/f'graph{index:02}.json').read_text())
        new=json.loads(gzip.decompress((HERE/'numerators'/f'graph{index:02}.json.gz').read_bytes()))
        expected=defaultdict(F)
        for row in old:
            if row['N_power']!=4:continue
            for powers,coefficient in row['terms']:
                for selected,minor in red.minors.items():
                    if minor:
                        monomial=tuple(powers[e]+int(e in selected) for e in range(9))
                        expected[monomial]+=F(coefficient*minor**2,row['denominator'])
        actual=defaultdict(F)
        for row in new['coefficients']:
            if row['N_power']==4:
                for powers,coefficient in row['terms']:
                    actual[tuple(powers)]+=F(coefficient,row['denominator'])
        expected={p:c for p,c in expected.items() if c}
        actual={p:c for p,c in actual.items() if c}
        assert actual==expected,index
        comparisons+=len(actual)
    return comparisons


def lower_loop_check():
    path=HERE.parent/'order-six/verify.py'
    spec=importlib.util.spec_from_file_location('order_six_independent',path)
    independent=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(independent)
    checked=0
    for rank in (2,3,4):
        external=independent.dense_inputs(rank)
        patterns=[vertices for count in (1,3) for vertices in combinations(range(6),count)]
        for shape in independent.calc.SHAPES:
            for odd in patterns:
                expected=independent.trace_polynomial_value(independent.calc.original_colour(shape,odd),rank,external)
                actual=independent.direct_colour(shape,odd,external)
                assert actual==expected,(rank,shape,odd)
                checked+=1
    trees={f'{a}+{b}':str(independent.direct_tree(a,b)) for a,b in ((1,4),(2,3))}
    assert trees=={'1+4':'14','2+3':'-4'}
    known=json.loads((HERE/'known_terms.json').read_text())
    assert known['tree_detector']==trees
    full_polynomials=0
    for shape,data in known['shapes'].items():
        for record in data['channels'].values():
            assert independent.calc.ce.is_alternating(independent.calc.to_ce(record['coefficients']),4,sl=True)
            full_polynomials+=1
    return checked,trees,full_polynomials


def archive_check():
    mode_count=term_count=0
    hashes={}
    scalar_orbits=0
    for index in range(50):
        path=HERE/'numerators'/f'graph{index:02}.json.gz'
        data=json.loads(gzip.decompress(path.read_bytes()))
        assert data['graph']==index
        assert data['original_chains']==graphs[index]['chains']
        assert data['automorphism_order']==graphs[index]['aut']
        assert data['all_original_marked_vertices']==list(range(10))
        assert data['pole']=='13/2'
        for name,expected in data['inputs_sha256'].items():
            actual=hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
            assert actual==expected,name
            hashes[name]=actual
        values=json.loads((HERE/'values'/f'graph{index:02}.json').read_text())
        assert values['graph']==index
        assert values['original_numerator_sha256']==hashlib.sha256(path.read_bytes()).hexdigest()
        assert set(values['color_rank_values'])<= {'2','4'}
        # Count every weighted orbit in every independent rank request.
        scalar_orbits+=sum(row['stats']['weighted_scalar_orbits'] for row in values['scalar_receipts'])
        mode_count+=len(data['mode_receipts'])
        term_count+=sum(len(row['terms']) for row in data['coefficients'])
        for row in data['coefficients']:
            for powers,coefficient in row['terms']:
                assert sum(powers)==13 and all(0<=p<=3 for p in powers)
    assert mode_count==532 and term_count==418530,(mode_count,term_count)
    return mode_count,term_count,scalar_orbits,hashes


def check():
    mode_count,term_count,scalar_orbits,hashes=archive_check()
    print('PASS original fifty-graph archive and input hashes',flush=True)
    colours=color_check(range(50))
    print('PASS independent half-edge boundary permutations',colours,flush=True)
    geometry=geometry_check((0,3,11,39))
    print('PASS original thirteen-edge density and vertex momenta',geometry,flush=True)
    planar=planar_check()
    print('PASS all fifty original planar numerator identities',planar,flush=True)
    lower,trees,alternating=lower_loop_check()
    print('PASS original matrix contractions and lower-loop alternation',lower,alternating,flush=True)
    paths=(Path(__file__),HERE/'known_terms.json',HERE.parent/'order-six/verify.py',
           ROOT/'notes/5d-cs-all-orders/sections/all_orders.tex',
           ROOT/'deepen/o3/higher_orders/four_loop_reduction/verify_four_point.py',
           ROOT/'code/htk/_bulk_period_worker.py',
           ROOT/'explore/ht-families/verify/vcore.py')
    hashes.update({str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in paths})
    return {'pass':True,'scope':'Complete original fifth-order detector; unique full cubic follows from the established local closedness and invariant cohomology theorem. No independent arbitrary-source fifth-order Ward replay is claimed.',
            'original_four_loop_graphs':50,'all_original_marked_vertex_positions':500,
            'exact_source_color_modes':mode_count,'detector_resistance_coefficients':term_count,
            'scalar_request_orbits':scalar_orbits,'independent_original_half_edge_color_tensors':colours,
            'original_grounded_laplacian_vertex_brackets':geometry,
            'original_thirteen_edge_density_checks':4,
            'planar_bare_times_U_identities':50,'planar_resistance_coefficients':planar,
            'direct_physical_theta_matrix_contractions':lower,
            'independent_tree_detector_values':trees,
            'complete_alternating_fifth_order_theta_polynomials':alternating,
            'input_hashes':hashes}


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--write',action='store_true');args=parser.parse_args()
    result=check();path=HERE/'verification.json'
    if args.write:path.write_text(json.dumps(result,sort_keys=True,indent=2)+'\n')
    else:assert json.loads(path.read_text())==result
    print(json.dumps(result,sort_keys=True,indent=2))


if __name__=='__main__':main()
