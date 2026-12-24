# The triple frame component at scalar count five

For every $k\ge7$, $T=2k-3$, take a global absolute class supported on $F_0=0$ in degree $T+12$ and principal weight $5T$. Its component of frame degree $21=5+7+9$ and scalar exterior count five **vanishes on the regular mixed representative**. This applies to arbitrary global classes. Combined with the [two primitive calculations](mixed-unary.md) it removes all of [count five](mixed-low.md) for the physical obstruction of any calibrated solved prefix.

## Two fewer arguments

Through order eleven the entire triple vanishes by the [simultaneous kernel](mixed-top-frame.md). Thus assume $T\ge21$. Extract the three group coefficients globally and restrict to the [regular scalar complex](mixed-three-square.md#an-absolute-scalar-complex-with-one-supported-coefficient) $C$, retaining the torus letter. The ordinary degree after extraction is $T-9$. The translation residue uses one exterior letter in the quotient supported in $f=Y_{0,1}$. It suffices to show
$$
 H^6(C[f^{-1}]/C)=0\quad\text{at}\quad
 S=5T,\quad P=0,\quad e+n=4T+22 .
$$
The localized ordinary group uses absolute planar degrees five and six at weight $2T$ by the [last-constant calculation](mixed-three-square.md#inverting-the-last-constant). Both vanish by the [planar theorem](planar-six.md) and the linear-field filtration. Hence it suffices to prove $H^7(C)=0$ at the same three weights.

Filter by the number $L_Y$ of commuting arguments and remove both translations at its preserving step as in the [ordinary calculation](mixed-unary.md#removing-both-translations-on-ordinary-cochains). Formula (3) there has $n=7,c=11$. With $b$ letters of type $D$ the sum $V$ of first indices, sum $W$ of second indices on commuting letters and sum $m$ of second indices on exterior letters satisfy
$$
             V=18-b,\qquad W=T-11+b,\qquad
                          m=L_Y+(T+11)/2 .
$$
One commuting argument would require $W=1$ in the two-translation quotient. Thus $L_Y\ge2$ and $m\ge18$. There are five remaining exterior slots. On the positive ideal $I^+$ with both species starting at index one the total frequency degree $d$ is at most $17-b_+$, where $b_+$ counts the $B$ arguments there. This uses the second translation already extracted.

It remains to prove
$$
             H^q(I^+)=0\qquad
              (q\le5,\ m\ge18,\ d\le17-b_+).                 \tag{1}
$$
The [induction on the number of $B$ arguments](mixed-unary.md#the-remaining-four-slots) reduces (1) to the corresponding claim on the ideal $I$ including $B_0$. In the induction an error with $r\ge1$ slots of index zero has remaining frequency degree at most $d+1\le17-(b_+-r)$. Degrees zero through three on $I$ vanish by the [low ideal calculation](mixed-three-square.md#one-and-two-ideal-arguments), since $d-m-4+b_+/2<0$.

## Uniform test in degrees four and five

Here $b$ counts all $B$ arguments in $I$. Apply the [translation and position argument](mixed-fourth-count.md#translation-and-the-top-frequency-degree) with $D=17-b$. Translation is injective through this degree since the eigenvalue $m+q-b/2-d$ is positive. It suffices to test the top degree $D$.

The [positive Witt calculation](mixed-positive-witt.md#uniform-witt-rank-certificates) uses the same position systems with multi-index sum $D-q+2b+s$, where $s$ counts alternating tails. At four free variables only the four tails with a single grounded quotient position occur, giving degree six as in the degree-five calculation. The integer minors and forward differences for the other systems give the following [counts](mixed-triple.log) over all $m\ge18$.
$$
\begin{array}{c|r|r|r}
  q&\text{systems}&\text{assignments with offsets}&
                    \text{exceptional pairs }(m,b)\\\hline
  4&111&252&0\\
  5&411&1317&15
\end{array}
$$
The remaining $m$ for $b=0$ are $18$ through $24$ and $27$. For $b=1$ they are $18$ through $23$ and $26$. No larger $b$ occurs. There are at most two quotient positions at $(18,0)$ and one in every other case.

Use the [restriction to the two subcomplexes](mixed-fourth-count.md#detecting-the-remaining-classes) for each exceptional pair. The smaller chain complex $A$ retains the indicated number of quotient positions or fewer. The larger $B$ allows one more if one of the $E$ slots has frequency power two. Put $U=B/A$. Restriction to $A$ detects the full class by the position filtration. With $r_i$ the rank of the $i$th boundary, the image tested on $A$ from $B$ has dimension
$$
                 \dim A_5-r_5(A)-r_6(B)+r_6(U).
$$
For five pairs the two ranks on $B$ exhaust its middle dimension directly. For example at $(18,0)$ the identity is $38909=12588+26321$. For the other ten pairs the [replay](mixed-triple.py) certifies the upper bound on $r_6(U)$ using sixteen reconstructed cocycles in total. Each integer vector vanishes on the chosen independent outgoing coordinates, is checked against every incoming column and has its own nonzero diagonal entry on the free coordinates. At $(18,1)$ the bounds are
$$
             r_6(U)\le3366-1272-3=2091,\qquad
                 1372-686-2777+2091=0 .
$$
The same image dimension is zero in every case. This proves (1) and the triple restriction.

The [shared rank code](mixed-fourth-count.cpp) uses five bits for frequency, five for the index and one for the species. A stored key has at most five letters. Only the generated boundary inputs can have six letters, with frequency sum at most eighteen. Run `python3 -IB mixed-triple.py | cmp - mixed-triple.log` with a C++20 compiler.
