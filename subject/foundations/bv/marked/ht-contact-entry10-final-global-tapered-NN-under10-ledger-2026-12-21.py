import sys
from fractions import Fraction as F
def I(lo,hi):return F(lo),F(hi)
def add(*rows):return sum(z[0] for z in rows),sum(z[1] for z in rows)
def tail(x,e):return x[0]-F(e),x[1]+F(e)
def allowance(e):return tail(I("0","0"),e)
base=I("0.00128882838","0.00219355671")
# Row-replacement accounting, because base is outward-rounded sum of
# exact component bounds with the old entries included (the historical
# coverage.py explicit ledger, then disjoint additions).
def replace(row,old,new):return row[0]-old[0]+new[0],row[1]-old[1]+new[1]
base=replace(base,I("-0.000073022263","0.000073098251"),
                  I("-0.00000304423574266831","0.00000312022341495014"))
base=replace(base,I("-0.000029672104","0.000157097472"),
                  add(I("0.0000003971478908274347","0.0000004104723095027850"),
                      I("0.00001110304547688872","0.00001184595117580695"),
                      I("0.00001230555645131663","0.00001341700927721124"),
                      I("0.00002080000198215318","0.00002333567895710486")))
# The exact historical squareledger.py included these two far tail
# allowances on unchanged signed far prefixes. Replacing the angular
# omission decreases the half width exactly by this rational amount.
old_far_tail=F("0.00004044339686281")+F("0.000007419104271633")
new_far_tail=F("0.00000718160945874130")
d=old_far_tail-new_far_tail
assert d>0
base=base[0]+d,base[1]-d
# Radius-1/8 old same-origin ball; same symbolic degree-9 prefix and refined disk guard.
base=replace(base,I("-0.000000073672955999","0.000000071215880999"),
             I("-0.0000000018890148131535172","-0.0000000005680594507135171"))
# Radius-1/8 old same-marker physical focal ball (not the PP annulus).
# Exact unchanged degree-9 signed prefix; only the complex disk remainder changed.
base=replace(base,I("-0.000006743376499","0.000006222104599"),
             tail(I("-0.00000026063594869584830","-0.00000026063594869584825"),
                  F(21998405341028,10**20)))
# Keep the original exact annular degree-10 prefix, replace just its analytic guard.
base=replace(base,I("0.000009640153626","0.000049505749337"),
             tail(I("0.000029572951481787995","0.000029572951481788003"),
                  F(27123929253325,10**20)))
# The published high-angle (b) prefix uses the same exact L12/N15 arrays.
# Only the low retained coordinate reciprocal-denominator integration changed.
base=replace(base,I("0.0001425844852787","0.0001837782208478"),
             add(tail(I("0.00005095028857708759","0.00005122631902196645"),"0.000000941051440000"),
                 tail(I("0.00011033679132790847","0.00011105895507578848"),"0.000000488038467570")))
# Across-2 signed L18 prefixes unchanged, for both physical labels.
# Independent exact polarized sharp-operator + radius-power Cauchy budgets.
old_across_tail=F("0.0000200889586725580")+F("0.0000183246102834653")
new_across_tail=F(3907131069711+2820806268954,10**20)
d=old_across_tail-new_across_tail
assert d>0
base=base[0]+d,base[1]-d
# The older near-radius-2 ordinary full-sphere slabs [2,5/2] and
# [5/2,3] with small [3/2,2] occur before the disjoint atlas. Round
# the old subtraction *inward* by at least 10^-15 to preserve safety.
old_near=add(I("0.0000224656588880","0.0001468622444448"),
             I("0.0000362931930819","0.0000705636728995"))
near_new=tail(add(I("0.00006372940912860968","0.00006372940912887061"),
                  I("0.00007436297538364527","0.00007436297538395458")),
           F(25534680426116+6080907262824,10**20))
assert old_near[0]<near_new[0]<=near_new[1]<old_near[1]
base=replace(base,old_near,near_new)
# Chord/Hessian plus exact degrees 14/12, for the two strict portions.
base=replace(base,I("0.0000645571380","0.0001067636180"),
             I("0.00008356900368439433","0.00008497199224471966"))
base=replace(base,I("0.0000238099690","0.0000643152350"),
             I("0.00004323496676709020","0.00004418852582256138"))
# Separately guarded larger-u inner / outer and larger-v whole. Both use L14.
OO=tail(add(I("-0.00000009227236721182624","-0.00000004067909316864323"),
            I("0.00000018994032716721294","0.00000025768693028888390"),
            I("0.0000005331669795541616","0.0000008368814292874627")),
        F(34306340369465,10**20))
PP=add(tail(add(I("-0.000001160571825965","-0.000001148506554405"),
             I("-0.000005347925015352575","-0.000004414929280037482")),
         F(12398817172434+15501634817820,10**20)),tail(add(I("-0.000003034157757326","0.000001559828156125"),I("-0.000002705186155760","0.000001298591074831")),F(870408211142+863005670772,10**20)),tail(add(I("-0.000002543420879748","-0.000001815085717792"),I("-0.000003126223962415","-0.000002428509229753")),F(5040131751587+4971845088697,10**20)))
# CLI: four fully completed larger-v disjoint bands; endpoints in listed order.
band=[I(*x) for x in [["0.000053581938124986934","0.00005358194480682791"],["0.00006348025692463256","0.00006348025712950022"],["0.00006157283262259773","0.00006157283262976874"],["0.00003889129933152975","0.00003889129933207409"]]]
assert all(a<=b for a,b in band)
nu=I("0.0003780925150817444623","0.0003800861244399634526")
nv=add(I("0.00007893318052759786","0.00008148319085098751"),*band)
NN=tail(add(nu,nv),F(1700832822806356,10**20))

ON=add(tail(I("0.0000150736342357894","0.0000150736342358962"),"0.00000115031815540349"),
       tail(I("0.0001100807837157324","0.0001100807837166725"),"0.00000202361811301901"))
OP=add(tail(I("0.00000144911078679477","0.00000144911078704358"),"0.00000044217035863384"),
       tail(I("0.00000820100064135438","0.00000820100065131598"),"0.00000085941646034871"))
PN=add(tail(I("0.0000961429446236954","0.0000961429450296786"),"0.00000253012064308928"),
       tail(I(sys.argv[1],sys.argv[2]) if len(sys.argv)==3 else I("0.0001509143541944240","0.0001509143543199573"),"0.00000249294117118539"))
labels={"OO":OO,"PP":PP,"NN":NN,"ON+NO":ON,"OP+PO":OP,"PN+NP":PN}
budget=sum(max(0,-z[0]) for z in labels.values())
entry=add(base,*labels.values())
assert len(labels)==6 and budget<base[0] and entry[0]>0
for k,x in labels.items():print(k,*(float(z) for z in x))
print("disjoint class negative budget",float(budget))
print("whole entry signed interval",*(float(z) for z in entry))
print("no collision tube added")

for z in entry: print('exact endpoint',z)
print('exact budget',budget)

print("midpoint-relative width exact",2*(entry[1]-entry[0])/(entry[0]+entry[1]))
print("under ten percent midpoint-relative",20*(entry[1]-entry[0])<entry[0]+entry[1])

print("exact u prefix",*nu)
print("exact v prefix",*nv)
print("exact NN total",*NN)
print("relative percent midpoint",float(200*(entry[1]-entry[0])/(entry[0]+entry[1])))

