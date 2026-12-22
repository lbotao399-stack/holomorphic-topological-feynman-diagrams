# The eight-current equation at determinant order eight

Suppose the interior and wall equations hold through determinant order seven. At determinant order eight write $R_h,H_h$ for their respective defects with $h$ vector arguments. Then the interior equations through five vector arguments have a polynomial solution on arbitrary jets.

At one and three vectors the form counts are ten and nine. After the five-translation shift the ordinary vector degrees are six and eight and the principal weights are $20$ and $25$. The [extension calculation](extension.md) applies, in particular $9\le 5+6$ and $9\equiv5\pmod 2$ in the latter case. The [fixed-count translation comparison](branch.md#translation-comparison-at-fixed-count) returns primitives in differentiated vectors. Subtract both changes and take the resulting defects.

Use all eight commuting root factors and retain the nonempty sector of each as in the [seven-factor calculation](seven.md). Average over permutations of the factors. The initial wall substitution in the consistency equation must contain at least eight currents. Only $R_5$ can contribute, without a gravitational replacement. Indeed $h+2w=21$, the lower components vanish and $w<8$ for $h>5$. Its coefficient on the eight independent currents is $8!t^8$ up to the common insertion sign and the bulk coefficient itself. It is a total boundary at length twenty-one.

For the map from eight cyclic degree-two factors to the eight positive gauge complexes, use the same two filtrations by marked factors and by their gauge length as in [that calculation](seven.md#the-kernel-and-the-cokernel). In the cokernel the excess at length twenty available for vectors and extra unmarked letters is at most $20-4b-2(8-b)=4-2b$, with $b$ marked factors. In the kernel at length twenty-one it is at most $21-6b-2(8-b)=5-4b$. Thus the unmarked factors agree with the cyclic complex through the outgoing gauge map. Its cohomology leaves one free closed current per unmarked factor. The marked lengths, symmetric current counts and vector degrees in the two total degrees are precisely
$$
\begin{array}{c|ccc}
 &\text{marked lengths}&\text{currents}&\text{vectors}\\
\hline
\operatorname{coker}&4&7&2\\
 &6&7&0\\
 &4,4&6&0\\
\ker &6&7&1\\
 &7&7&0 .
\end{array}
$$
The entries with vectors vanish by the [order-eight frame comparison](isotropy8.md). In the zero-vector entries apply the [common-current calculation](darboux.md) with $n=8$ and $s$ currents. The horizontal shape is $(8-j,8-j,8-s+j,8-s+j)$. With seven currents the first two columns occupy at least six slots, exceeding the available four or five. With six they occupy eight, exceeding the available six.

Consequently $H^{20}(\operatorname{coker})=H^{21}(\ker)=0$. The two exact sequences through the image give an injection in total degree twenty-one. On the cyclic source this is the integrated vector complex with eight symmetric currents, by the [gauge and translation calculation](current.md). Hence $R_5$ has a primitive with four vectors and eight arbitrary closed two-forms. Moreover the same two vanishings give **surjectivity** onto the eight-factor total cohomology in degree twenty. After killing $R_5$ the averaged eight-factor projection of $H$ is a total cocycle. Modulo a total boundary it is therefore a polynomial in eight free currents and four vectors. This latter observation only concerns the averaged restriction.
