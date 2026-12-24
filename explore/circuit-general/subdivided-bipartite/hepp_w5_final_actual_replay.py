"""Cold mixed-interpolation and double-sum replay for the exact physical W5."""
import json,sys
from fractions import Fraction as F
from pathlib import Path

from hepp_w5_full_mode_certificate import reconstruct_with_infinity, sum_from_reconstructed
from hepp_w5_independent_mode_partial_fraction import check
from hepp_w5_global_exact_pi_bracket import bracket

def main(path):
    data=json.loads(path.read_text())
    assert data["baseline"]=="a2a2f09724735498075b8050a9ec0b02d33f87c7"
    assert tuple(data["edges"])==("01","02","03","04","05","12","23","34","45","56","61","07","73")
    assert tuple(data["source"])==(-3,2,0,1,-2,0,1,1)
    v={int(n):F(w) for n,w in data["mode_fractions"].items()}
    assert set(v)==set(range(40))|{41}
    nodes={int(y):int(z) for y,z in data["pole_numerator_nodes"].items()}
    J=int(data["pole_numerator_derivative_at_196"])
    A,B=map(F,data["Infinity_coefficients_x_minus_6_x_minus_8"])
    assert (A,B)==(F(4199,2688),F(7934495,7168))
    assert sorted(nodes)==[a*a for a in range(15)] and nodes[196]==J==0
    assert all(nodes[a*a] for a in range(14))
    p,d,N=reconstruct_with_infinity(v,A,B,pole_nodes=nodes,endpoint_derivative=J)
    assert list(sorted(v)[N:])==data["holdout_indices"]==[38,39,41]
    assert [p.degree(),d.degree()]==data["reduced_numerator_denominator_degrees_in_y"]==[52,55]
    Z,G=sum_from_reconstructed(p,d)
    assert tuple(Z)==(F(87823,113400),-F(670943,285120),F(117199,39424),F(0))
    assert tuple(G)==(-F(2741663,1020600),-F(643541,1995840),F(117199,39424),F(0))
    assert [G[0],G[1]/6,G[2]/90]==list(map(F,data["original_pi3_pi5_pi7"]))
    check(v,A,B,nodes,J)
    lo,hi=bracket(G,21)
    assert (lo,hi)==tuple(map(F,data["original_certified_lower_upper"]))
    assert lo>0
    print("positive exact original graph interval",lo,hi,flush=True)

if __name__=="__main__":
    main(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name("hepp_w5_final_actual_receipt.json"))
