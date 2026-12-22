# Strict increasing differences for the continuous 7–8 raw crossing family

This is a finite-branch transport statement, not merely an adjacent integer endpoint comparison. Fix any one actual protected primitive/36-error tuple as in the immutable finite checker at commit 9842a664b6ac711c162e0a89c09cf74423ee0c14, certificates/ht-protected-first-eight-7-8-raw-gap-derivative. Let V(s,u)=U(1/s,u), with the labeled high/early crossings and common unshifted raw source U from that proof, for 128<=s<=240 and 1/8<=u<=1/7. Here u is the continuous reciprocal early count, with no claim of a graph at fractional count. At chart seams the same labeled simple branch is used.

Set S*=30720/226=15360/113. For 128<=s<=240 define m(s)=56/17221 for s<S* and m(s)=56/13878 for s>=S*. Then pointwise on the verified rectangle, with one-sided differentiation at external faces,

  partial_s partial_u V(s,u) > m(s)/s^2.

Consequently, for any s1<s2 in [128,240] and any u1<u2 in [1/8,1/7],

  V(s2,u2)-V(s2,u1)-V(s1,u2)+V(s1,u1)
    > (u2-u1) integral_[s1,s2] m(s) ds/s^2.

The integral is explicit by splitting at S*: within a single range use m*(1/s1-1/s2). Thus any proper early reciprocal-count interval has a growing raw-source increment, with a uniform slope proportional to its width. In ordinary early count r=1/u, the corresponding mixed derivative obeys partial_s partial_r V(s,1/r) < -m(s)/(r^2*s^2) for 7<=r<=8. Neither assertion determines the individual sign of partial_s V or monotonicity of the gauge gap. No extension of the fractional-u claim beyond s=240 is justified by the integer-only analytic tail.

Exact audit: put B=2^92, H=4822204993036083068778897327. The published finite cover has 0<D<=H/B, and N=D^3*partial_t partial_u U. For the full finite range use -N>=14871437192588744451273588/B. On s>=S*, use -N>=18454488176982232084883980/B: slabs 0–6 of rectangle (1,3) give this bound by the exact reruns in the cold replay below, and the other 15 rectangles give it on their entire ranges. The shared boundary t=226/30720 belongs to closed slab 6 and may use its bound. The two positive strict cross products d*B^2*(-B*N_bound)-56*H^3 are, respectively,

  d=17221: 79207245271809589145977750385311840344243783145341294692660410934168837564865720;
  d=13878: 333405997578084908444348180527661307219090717754562207668074941600284411121835192.

Indeed -partial_t partial_u U >= (-B*N_bound)*B^2/H^3, and dt/ds=-1/s^2. Integrate first in u and then s. At the integer endpoints u1=1/8,u2=1/7, widths cancel the factor 56 and the stronger finite bound for s>=15360/113 is >1/(13878*s^2). In particular this also strengthens the common all-seven bound at s>=144, since the previously certified six other margins and the integer 7–8 tail at s>=240 are all larger. The stronger threshold below 144 stated here applies only to the 7–8 finite continuum strip, not to the other pairs.

The fractional-count statement uses the original finite atlas only. For the common integer-pair corollary use the [six other certified margins](PROOF.md) and the separately proved [7–8 tail margin 1/(1000s²)](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/e6f4d7f2b7537216c11ac9e1d1423ca8a5dc3fa5/certificates/ht-a67-s240-raw-tail/README.md).

## Independent replay

Use the [unchanged finite checker](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/9842a664b6ac711c162e0a89c09cf74423ee0c14/certificates/ht-protected-first-eight-7-8-raw-gap-derivative/checker.cjs) and the two authenticated inputs (same hashes and provenance as the [finite certificate](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/9842a664b6ac711c162e0a89c09cf74423ee0c14/certificates/ht-protected-first-eight-7-8-raw-gap-derivative/README.md)). Run `node checker.cjs OLD ALIGNED 1 3 SLAB` for each integer SLAB from 0 through 6; all seven exited zero. No source extracts are redistributed. The republished standard-output receipt contains only enclosures/counters of the checked subdivisions:
```
slab0.exit 0
{"st":0,"mask":"11100000","calls":20,"unsplit":5,"splits":3,"seams":28,"accepted":17,"Nmax":"-719593656595064029714853554"}
{"rectangle":[1,3],"slabs":[0,0],"result":[20,5,3,28,17,"-719593656595064029714853554"]}
slab1.exit 0
{"st":1,"mask":"11100000","calls":20,"unsplit":5,"splits":3,"seams":28,"accepted":17,"Nmax":"-136659447689289900296959676"}
{"rectangle":[1,3],"slabs":[1,1],"result":[20,5,3,28,17,"-136659447689289900296959676"]}
slab2.exit 0
{"st":2,"mask":"11110000","calls":24,"unsplit":4,"splits":4,"seams":28,"accepted":20,"Nmax":"-1238803002593017503678284569"}
{"rectangle":[1,3],"slabs":[2,2],"result":[24,4,4,28,20,"-1238803002593017503678284569"]}
slab3.exit 0
{"st":3,"mask":"11110000","calls":24,"unsplit":4,"splits":4,"seams":28,"accepted":20,"Nmax":"-647821969360789850658829109"}
{"rectangle":[1,3],"slabs":[3,3],"result":[24,4,4,28,20,"-647821969360789850658829109"]}
slab4.exit 0
{"st":4,"mask":"11110000","calls":24,"unsplit":4,"splits":4,"seams":28,"accepted":20,"Nmax":"-95025769672795285743524266"}
{"rectangle":[1,3],"slabs":[4,4],"result":[24,4,4,28,20,"-95025769672795285743524266"]}
slab5.exit 0
{"st":5,"mask":"11111000","calls":28,"unsplit":3,"splits":5,"seams":28,"accepted":23,"Nmax":"-1086884629231810180835301103"}
{"rectangle":[1,3],"slabs":[5,5],"result":[28,3,5,28,23,"-1086884629231810180835301103"]}
slab6.exit 0
{"st":6,"mask":"11111000","calls":28,"unsplit":3,"splits":5,"seams":28,"accepted":23,"Nmax":"-556192943360753818701703802"}
{"rectangle":[1,3],"slabs":[6,6],"result":[28,3,5,28,23,"-556192943360753818701703802"]}
```
