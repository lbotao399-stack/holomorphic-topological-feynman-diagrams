# Which cotangent wheel trace is actually used?

## Resolved convention

For a first-order cotangent interaction β V γ, the wheel is a single DIRECTED base trace on the γ complex. The dual β field is the input/output pairing partner on every arm, not a second independent species whose unshifted canonical-dual trace is added. If one elects to compute with a symmetrized doubled Hessian instead of the directed contraction, its ordinary one-half Gaussian coefficient multiplies the sum of base and ODD-SHIFTED dual traces. Those two are equal, and the half reproduces one base trace. The unshifted equal-weight scalar-plus-canonical cancellation from the preceding note is a correct statement about a different supertrace prescription, not the cotangent wheel.

## Repository anchors and primary conventions

- In the repository's main-tree [matter triangle](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/main/subject/physics/chiral/triangle.md#L44-L54), the antifield-orientation argument gives out-degree one and a pure matter cycle β→γ. The two cyclic color factors are explicitly Tr_R(t_B t_C t_A) and Tr_R(t_C t_B t_A). These are TWO cyclic routings in R, not a wheel in R plus another in the dual R*. The β label and the odd Wick signs are retained at the vertices; that is exactly why no additional block should be supplied. The accompanying [matter product convention](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/main/subject/physics/chiral/products.md#L9-L12) fixes the ordered c γ β interaction. These files are four-dimensional matter examples of the directed convention, not a derivation of a global sphere determinant by themselves.
- In the research branch's [specified rank-two cotangent BF wheel](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/research/ht-kernel-frontiers-20261220/explore/circuit-general/subdivided-bipartite/hepp_HT_rank2_BF_wheel_orientation_cancellation.md), the interaction is ½⟨B,[A,A]⟩, the propagator joins B to A, and a fixed A-type background vertex gives one base factor P ad_(A_i). That note's Str[(Σ t_i P ad_(A_i))^n]/n is the directed A-block prescription, not an assumed unshifted direct sum. Neither repository statement identifies the prior arbitrary compact sphere harmonic fixture with a fully quantized gauge anomaly calculation.
- The closest primary reference is Gwilliam–Rabinovich–Williams, [Quantization of topological-holomorphic field theories: local aspects](https://arxiv.org/abs/2107.06734), §2.2.3 and §2.4.1. Section 2.2.3 gives BV fields A⊗g[1] and A⊗g*[m+n−2]·d^nz with action pairing B against QA+½[A,A]. At m+n=2 this is base g[1] and canonical dual g*[0], a relative odd shift. Section 2.4.1 gives the charged-matter local algebra L with P[−1] and P*[m+n−2] and the dual action; using L=E[−1] (Definition 2.2) gives BV base P[0] and dual P*[1] at m+n=2. The globally named holomorphic volume factor becomes K_Σ in the compact surface comparison. Thus the absolute shift differs between BF and charged matter, but the relative odd parity agrees. This is the Costello–Gwilliam style BV convention actually used for these local models, not the unshifted Serre pair.
- Gwilliam–Williams, [The holomorphic bosonic string](https://arxiv.org/abs/1711.05823), §4.1.1, give the explicitly directed β,γ ports and βγ edges and describe one-loop wheels with edges of one uniform type. Gwilliam–Williams, [Higher Kac–Moody algebras and symmetries of holomorphic field theories](https://brianrwilliams.github.io/papers/higherkm.pdf), §3.1 and Proposition 3.9, use the mixed current vertex ⟨β,α·γ⟩ and a representation trace over V. The last result is evidence for the representation bookkeeping, not a claim that its holomorphic anomaly formula applies to this compact HT harmonic source term.

## Why one directed trace equals half of the ODD-shifted doubled one

For a fixed even test coefficient, write the degree-one insertion V_A and odd propagator P_A on the base. At each vertex there is one base port and one cotangent port; every edge pairs the two types. Following a directed loop from the gamma output to the next beta input gives P_A V_A on the base (or its trace-cyclic equivalent with consistent signs). In a formal quadratic Gaussian with bilinear form β(D+δD)γ, Wick contraction gives the determinant of the base linear map, not the product of two independent determinants. This can also be checked by the relative off-diagonal Hessian: symmetrizing the β–γ quadratic form counts each base/dual matrix cycle twice, and the one-half logarithm removes that duplication. An overall sign depends on the chosen Gaussian/effective-action convention; the relative block sign does not.

Use the even integrated transpose between A and the unshifted canonical-dual B. In the conventions of the previous paired note, P_A^!=P_B and V_A^!=−V_B. Since P,V are odd, (P_A V_A)^!=V_B P_B. For a cyclic product with n insertions, moving an initial odd V_B past the other 2n−1 odd factors gives an extra MINUS in the supertrace; cyclic rotations of the full even P_B V_B blocks do not give that minus. Consequently Str_B[(P_B V_B)^n]=−Str_A[(P_A V_A)^n] before the shift, also for the suitably reversed labeled product. On B[1] the usual transport of the differential and odd insertion gives P→−P and V→−V, so PV is unchanged while the block supertrace flips. Thus ½(Str_A+Str_(B[1])) of the doubled wheel is exactly the directed base trace. If the base block was shifted instead (the BF m+n=2 convention), the shared base overall sign changes accordingly; the relative agreement is unchanged. Taking an unshifted SUM of both blocks instead would make it zero and is not a replacement for the directed Wick contraction.

## Direct finite check

Take a two-dimensional base complex A with a0 even, a1 odd; P_A a1=a0, V_A a0=a1, other actions zero. Pair a0 with b2 and a1 with b1 in dual B where b2 is even and b1 odd, compatible with unshifted rank-two complementary degree. Explicit graded transpose gives P_B b2=−b1 and V_B b1=−b2. Therefore T_A=P_A V_A has eigenvalue 1 on a0, and T_B=P_B V_B has eigenvalue 1 on b1. At every n≥1 the traces are +1 and −1, respectively; after odd shifting B its eigenvalue-1 state is EVEN and contributes +1. Thus Ber(I+tT_A)=1+t, the unshifted doubled Berezinian is 1, and the shifted doubled Berezinian is (1+t)^2. Half its logarithm is exactly log(1+t), the single directed base value. This is independent of a choice of physical sign for the logarithm and directly detects the odd cyclic rotation sign.

Consequently the sphere scalar harmonic result cannot be canceled simply by appending an unshifted canonical-dual character and calling it the cotangent loop. The actual directed convention, or equivalently the correctly shifted doubled one with one-half, uses the single base harmonic term. This fixes the representation bookkeeping of the specified wheel only; it does not settle residual fields, interacting BV quantization, the full compact Ward sum, or any anomaly.

## Exact finite wheel replay

```javascript
const mult=(a,b)=>a.map((r)=>b[0].map((_,j)=>r.reduce((z,x,k)=>z+x*b[k][j],0)));
const id=[[1,0],[0,1]];
const pa=[[0,1],[0,0]], va=[[0,0],[1,0]], pb=[[0,0],[-1,0]], vb=[[0,-1],[0,0]];
const a=mult(pa,va), b=mult(pb,vb), alt=mult(pb.map(r=>r.map(x=>-x)),vb.map(r=>r.map(x=>-x)));
const str=m=>m[0][0]-m[1][1];
let aN=id,bN=id,cN=id;
for(let n=1;n<=6;n++){
  aN=mult(aN,a); bN=mult(bN,b); cN=mult(cN,alt);
  const record=[str(aN),str(bN),-str(cN),(str(aN)-str(cN))/2];
  if(record.join(',')!=='1,-1,1,1')throw Error('shifted wheel mismatch');
  console.log(n,record);
}
```
