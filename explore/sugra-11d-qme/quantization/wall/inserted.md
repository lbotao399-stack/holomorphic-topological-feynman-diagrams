# Which eighth-order terms enter the two marked tests?

Suppose the [local equations](heat.md) hold through determinant order seven. At order eight suppose the bulk defects with $1,3,5,7$ vector arguments have been removed. Write $H_8$ for the remaining wall defect, with no vanishing assumption. Let $R_{9,h}$ be the ninth-order bulk defect in $h$ vectors and $(23-h)/2$ closed forms.

There are two separate issues in using the [marked-pair criterion](compatibility.md). One is the contribution of $H_8$. The other is producing a compatible primitive from the ninth-order gauge equations. Here we reduce the first issue to a truncated system of equations on eight copies of $\mathfrak{sl}_2$ with at most two extra arguments in specified representations. The reduction includes the one-loop terms with unrestricted internal colour.

## Consistency through five vectors

Every $R_{9,h}$ with $h=1,3,5$ is closed under the vector differential. Indeed in the interior identity the lower defects can enter only at tree level with an order-one vertex, since an interior one-loop contact vanishes by reflection. The cubic $YFF$ would need $R_{8,h+2}$ and the curvature vertex would need $R_{8,h-2}$, both zero. A negative vector count is absent. At $h=1,3$ the form counts are eleven and ten, and the ordinary vector degrees after the translation shift are six and eight. The [ordinary principal weights](branch.md#grading-and-the-two-different-truncations) are $25,30$ respectively, by $P=5(2n-2-w)$ for $w$ forms. The [extension calculation](extension.md) applies since $10\le6+6$ and the parities agree in the second case. Thus one may take $R_{9,1}=R_{9,3}=0$.

No $R_{8,x}$ can enter the ninth-order wall identity through five vectors. A tree would require a wall vertex of order one, absent by the [initial equations](initial.md). At one loop let $b$ count the bulk vertices including $R_{8,x}$ and let $j$ count their internal edges with both ends in the bulk. Then $j\le b$, since there is at most one cycle. Every other bulk vertex has two vectors. The wall cannot consume a bulk vector, since a closed edge must have a potential end. Thus the exterior vector count is at least
$$
                 x+2(b-1)-j\ \ge\ x+b-2\ \ge\ 8 ,
$$
using $x\ge9$. At order nine the only bulk term left in the wall identity through five vectors is $R_{9,5}$ evaluated on nine gauge currents. The gravitational part of a current substitution adds two vectors.

Denote by $d=d_g+d_X$ the order-zero derivative of the wall equation on a wall input, and by $T$ its order-one derivative. Keep the insertion signs of the [heat identity](heat.md#the-two-identities). The wall equation through five vectors consequently reads, in the convention with each insertion on the left,
$$
           d H_9 + T H_8 + \Phi(R_{9,5}) = 0 ,
$$
where $\Phi$ inserts the initial current with its coupling. The identity
$$
                             dT+Td=0
$$
holds even on a wall input that is not gauge invariant. To see this, differentiate $\mathcal F'\mathcal F=0$ at the initial solution in that direction. The term containing $\mathcal F''$ has order at least two in addition to the order of the input, since both defects vanish through order one. The order-one part of the composition of derivatives is the asserted anticommutator. The bulk derivative of a wall input is zero. All signs here can equivalently be fixed by adjoining an odd scalar for an odd input.

## Three operations

On $H_{8,x}$ there are $x$ vector slots and $20-x$ gauge slots. Write $h,q$ for the output counts in the consistency equation. The complete list of operations in $T$ is as follows.

| Operation | $h$ | $q$ | Restrictions for $h\le5$ |
|---|---:|---:|---|
| $YFF$ with $r$ gravitational substitutions among the other two leaves | $x-1+2r$ | $24-x-2r$ | $0\le r\le2$, $1\le x\le6-2r$ |
| $Y\wedge c_4$ | $x+3$ | $20-x$ | $1\le x\le2$ |
| Open hexagon with $r$ transport vertices | $x+r$ | $23-x-r$ | $0\le r\le5$, $0\le x\le5-r$ |

The first two rows differentiate the given cochain in a vector. At one loop all bulk vertices have exactly one potential each, hence the number of bulk edges equals the number of bulk vertices. The real rows supply no time differential. The five complex time rows need a cycle of length six, with no bridges. A run of bulk vertices between two wall vertices would require an extra bulk edge. Thus all edges are open. The hexagon differentiates the cochain in two gauge letters, contracting along five matrices, each either a scalar transport or an adjoint gauge action.

## The internal colours

Use the [orthogonal root frame](projection.md#the-first-bulk-change) and let $\mathfrak h=\mathfrak{sl}_2^{\oplus8}$ denote the resulting subalgebra of $\mathfrak e_8$. Under $\mathfrak h$ write $U_S$ for the tensor product of defining two-dimensional representations on the factors in a set $S$, trivial on the other factors. Then
$$
       \mathfrak e_8=\mathfrak h\oplus\bigoplus_{S} U_S ,
       \qquad |S|=4,\qquad 248=24+14\cdot16 .
$$
Indeed the sixteen frame roots have a single weight $\pm2$ in this basis. The other 224 roots have four weights $\pm1$, with all sixteen choices occurring on each of fourteen supports. The [root enumeration](inserted.py) uses the Euclidean roots $\pm e_i\pm e_j$ and the half-integral sign vectors with evenly many minus signs. The weight strings give the displayed tensor products. Distinct summands, separating the eight adjoints in $\mathfrak h$, are pairwise orthogonal for the invariant metric by inequivalence and self-duality. Also $[U_S,U_S]$ belongs to $\bigoplus_{i\in S}\mathfrak{sl}_{2,i}$ by adding the weights. No $U_S$ has a zero weight for the complete Cartan.

Take all exterior colours in $\mathfrak h$. Each of the five matrices in the hexagon preserves every summand. It follows that the Hessian of $H_8$ is used only with either two arguments in the same adjoint or two arguments in a single $U_S$. In the latter case every gauge action on the path must have colour in a factor of $S$. This includes the case with no gauge action, in which the entire pairing is used. Keeping only the eight adjoints would omit the fourteen additional traces.

To compute $dZ$ on these components one needs only the same two types of restriction of $Z$. The gauge differential on two $U_S$ letters is the module differential on their jets plus the term obtained by bracketing those two letters into $\mathfrak h$. There is no dependence on a third such letter or on two different supports. The vector differential preserves these restrictions.

## Precise sufficient equations

For $k=8$ or $7$ keep exactly $k$ active simple factors in the output. This projection commutes with $d$, since the simple factors commute and bracketing within a factor preserves its presence. Count every allocation of the slots to the active factors. In a purely adjoint component an active factor requires at least two letters by constant invariance.

Find one order-eight wall cochain $Z$ of length nineteen with $40+x$ derivatives at vector degree $x$ such that
$$
                             dZ=H_8
$$
on the following profiles only. If the two tests are used together, impose both sets of equations on the same $Z$. A profile specifies counts, with all permutations, colour tensors and momentum polynomials retained. The following are sufficient tests, so profiles on which a colour trace happens to vanish can be kept.

* On pure $\mathfrak h$ inputs let $a$ be the number of active factors. For the first tree keep $a\le k\le a+2-r$ in its range from the table. For the second keep $a=k$. Each initial gauge current uses just one factor.
* For a pure adjoint hexagon replace one count $m\ge2$ by $m-2+5-r$. Keep the input if the result has $k$ positive counts and none equal to one, for some choice of the count and $r$ in the table. All gauge actions must act in that same factor.
* For a hexagon with two $U_S$ arguments there are $18-x$ remaining gauge inputs. The four counts outside $S$ must each be zero or at least two. The four counts inside $S$ are arbitrary nonnegative integers. Distribute the $5-r$ additional gauge actions among the four inside counts, allowing any split. Keep the input if some split in the table gives $k$ positive counts and none equal to one.

In particular the pure equations require at least $k-2$ active factors and $x\le6$. The two-marked equations require at least $k-4$ active factors outside $S$ and $x\le5$. The [counts](inserted.log) list profiles up to sorting the counts, separately inside and outside each support in the last test. Sorting counts in this enumeration is not a symmetry assumption on the cochain.

For this criterion require $Z$ to be invariant under constant $\mathfrak h$ and positive on its vector and $\mathfrak h$ arguments. Allow arbitrary orders, including zero, on the two $U_S$ arguments. Extend by zero on all other colour components. This still suffices for the algebraic heat identity, which is defined for arbitrary inputs. Both $dZ$ and the restriction of $TZ$ to $\mathfrak h$ obey the relative conditions on their $\mathfrak h$ arguments. Indeed constant insertions use only the invariance of $Z$ under that subalgebra, and the [transport test](heat.md#relative-tests-in-the-wall-operation) uses positivity on the external slots alone.

Now $T(H_8-dZ)$ vanishes on the projected outputs through five vectors by the table and the colour calculation. There the wall equation becomes
$$
                       d(H_9-TZ)+\Phi(R_{9,5})=0 .
$$
This statement does not require an eighth-order primitive on all of $\mathfrak e_8$, nor does it claim one exists on the displayed profiles. Obtaining the indicated $Z$ and passing from the projected ninth-order equation to a compatible pair of observations are additional steps.
