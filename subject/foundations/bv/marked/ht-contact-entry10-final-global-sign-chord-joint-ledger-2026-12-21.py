import sys
from fractions import Fraction as F
def I(lo,hi):return F(lo),F(hi)
def add(*rows):return sum(z[0] for z in rows),sum(z[1] for z in rows)
def tail(x,e):return x[0]-F(e),x[1]+F(e)
def allowance(e):return tail(I("0","0"),e)
base=I("0.00128882838","0.00219355671")
OO=allowance("0.00017167955018183797")
PP=allowance("0.00035389478935312895")
NN=tail(add(I("0.0003468685826470044","0.0004113217782748052"),
            I("0.0002215647628359292","0.0003739038280495890")),
        "0.00014835850971362180")
ON=add(tail(I("0.0000150736342357894","0.0000150736342358962"),"0.0000068017810201151"),
       tail(I("0.0001100807837157324","0.0001100807837166725"),"0.000013097979689436"))
OP=add(tail(I("0.00000144911078679477","0.00000144911078704358"),"0.0000025768848384750"),
       tail(I("0.00000820100064135438","0.00000820100065131598"),"0.0000044662607429120"))
PN=add(tail(I("0.0000961429446236954","0.0000961429450296786"),"0.000088984404256344"),
       tail(I(sys.argv[1],sys.argv[2]) if len(sys.argv)==3 else I("0.0001509143541944240","0.0001509143543199573"),"0.000094720736761220"))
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
