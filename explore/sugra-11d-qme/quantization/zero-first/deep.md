# Vanishing of the ordinary image at sufficiently deep support

Use the [absolute complex](../origin/puncture.md), at order $k\ge7$, $T=2k-3$, ordinary degree $d=T+12$ and principal weight $5T$. Write $F_j$ for the homogeneous degree-$j$ part of the closed two-form. For $r\ge0$ let $Z_r$ be the support $F_0=\cdots=F_r=0$. Then
$$
 \binom{r+6}{5}-(r+2)\ge 3T+19
 \quad\Longrightarrow\quad
 H^d_{Z_r}(E(5|10))_{5T}\longrightarrow H^d(E(5|10))_{5T}
 \quad\text{is zero}.                                         \tag{1}
$$
In particular the image from $Z_2$ vanishes at order seven, and that from $Z_3$ vanishes through order eighteen. The restriction of ordinary cohomology to the complement of any such $Z_r$ is injective. In the problem of [simultaneous support](origin.md), if a class supported on $Z_1$ is zero on $F_2\ne0$ there, its ordinary image is zero at order seven. This follows from the support exact sequence. It does not give a vanishing result for the remaining restriction to $F_2\ne0$.

## A commuting family

Choose a coordinate $z$, and call the other four coordinates horizontal. Use the family of forms
$$
 q=dz\wedge dR,\qquad \deg R\le r+1,
$$
with polynomials in $z$ alone divided out. Here $dR$ is the spatial exterior derivative. This space has dimension $M=\binom{r+6}5-(r+2)$ and every pair wedges to zero. Complete a homogeneous basis of the family to a basis of the form tests through order $r$. Forgetting support factors through support in the $M$ family coordinates alone. The latter support can be larger than $Z_r$. No comparison isomorphism is required.

By the [commuting residue calculation](projection.md#the-two-residues), an ordinary cocycle in this image can be represented by
$$
                          D_{q_1}\cdots D_{q_M} c,
$$
where $D_q=[\partial_q,Q]$, $\partial_q$ varies the form in direction $q$, and $c$ is the simple-pole coefficient, independent of every family coordinate. It has degree $d$, since the $M$ simple poles cancel the support shift. The finite augmented Čech resolution gives this formula on each cochain even when the intermediate signed weight spaces are infinite dimensional.

On polarized tests each operator acts by the bracket in one slot. A vector $Y$ first gives, up to sign,
$$
      \mathcal L_Y(dz\wedge dR_1)
       =d(Yz)\wedge dR_1+dz\wedge d(YR_1).
$$
The second action gives the vector
$$
      V=\big(dz\wedge dR_2\wedge d(Yz)\wedge dR_1\big)^\sharp,
      \qquad Vz=0 ,
$$
where contracting the volume with a sharp vector returns its four-form. The third gives $dz\wedge d(VR_3)$, the fourth zero. In particular any two or three actions on a vector depend only on $Yz$. On a closed two-form $B$ the first action gives $(dz\wedge dR_1\wedge B)^\sharp$, again horizontal. Its next action gives a form with factor $dz$, and the third vanishes. On a translation $t$ a single action already gives $dz\wedge d(tR_1)$ in the family. Insertion into $c$ vanishes, and a second action gives zero.

Insert the five translations and pass to integrated symbols of length $m=d-5=T+7$. A component with $w$ two-forms therefore requires
$$
                  M\le 3(m-w)+2w=3m-w.                         \tag{2}
$$
The principal weight $5T+10$ is odd and every vector weight is even, so $w$ is odd. If $M\ge 3m-2$, only $w=1$ can occur. Even then there is room for at most one missed action in (2), so every vector takes at least two actions. The whole symbol depends on each vector $Y$ only through $Yz$.

## The last component

The [five-translation projection](../../curvature-coupling/third-order/constant-forms/tower/translation.md#1-five-translations-on-chains) is a chain map before taking invariants. Call its one-form component $C$. In the three-form equation the only remaining term is the substitution $(F\wedge F)^\sharp/2$ at a vector slot of $C$. Thus for any three form waves and $m-2$ other vectors the sum over the three possible bracket pairs is zero.

Use exponential waves, with the exponential suppressed in the following polarizations. At momentum $r'$ take the third form $r'\wedge s$, with $s$ arbitrary. Let $P$ be the desired momentum of the replaced vector. For momenta $p$ and $P-p$ take the two other forms
$$
                        p\wedge r',\qquad (P-p)\wedge s.
$$
They are closed. Both cross pairs with $r'\wedge s$ wedge to zero. The remaining pair gives a divergence-free vector at $P$ whose $z$ component in volume order is
$$
                 \det\nolimits_{\rm hor}(p,r',P,s).
$$
The determinant uses only horizontal components. For generic $P,r',s$ one can choose $p$ making it nonzero. The balance equation involves $P,r'$ and the other vector momenta only, so places no further restriction on $p$. Thus $C$ vanishes at arbitrary generic balanced momenta and polarizations. Indeed it sees just the $z$ component of that vector. Every closed form polarization at nonzero $r'$ has the indicated form.

The [balanced slot resolution](../../curvature-coupling/third-order/constant-forms/translation.md#the-translation-condition-and-the-complexes) excludes terms supported only on exceptional momenta. Off the common origin eliminate a nonzero momentum. Its slot is locally free, and the other independent slot modules are torsion-free, by the divergence relation for vectors and the exterior Koszul sequence for forms. Their external tensor product embeds into a free module. At the common origin the depth is at least $m-5>0$. Hence $C=0$ in the integrated quotient. The ordinary class is zero by the five-translation comparison. Equivalently average at the end, since the action of $SL_5$ on ordinary cohomology is trivial by linear-field insertion. No averaging of the distinguished covector $dz$ is used before the three-form equation.

Run `python3 -IB deep.py | cmp - deep.log` here. The [integer checks](deep.py) verify the action counts and the polarized wedge and divergence identities. Equation (1) follows from (2) and the three-form equation in every indicated degree.
