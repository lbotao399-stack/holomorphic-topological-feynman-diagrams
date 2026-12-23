# Sections away from root torsion

Let $\mathcal H^Q$ be the degree-$Q$ gauge cohomology sheaf including the canonical twist, and use the [open spatial degree filtration](axis-local.md#the-local-subcomplex). On its associated piece put
$$
                     q=Q-2s-4r ,
$$
where $s,r$ count the closed two-form and four-form currents. Keep all their jets as a separate tensor. The open part in spatial degree $q+\ell$ has positive additional degree $\ell$ only on the torsion submodule. Indeed it has no such degree at the generic point of the line. In this calculation we quotient the open part by its torsion. The [root calculation](root-torsion.md) controls that submodule separately.

## Global rank calculation

On the associated piece a new closure strictly lowers the open spatial degree. Therefore the first-jet bundle $\mathcal N$ of the [lattice calculation](lattice.md) has only open words, of lengths two through five, and its lowering only joins pairs. A change of frame in the open part can involve the current jets only through a closure. In the eliminated momentum convention the Taylor substitutions on the old cycles cancel by the diagonal gauge action. This also follows by taking the splitting differential before the single-axis calculation. Thus the current factor stays separate on the whole graded sheaf. At a root the open torsion-free quotient $\mathcal F$ is generated over the local ring by the [same principal parts](lattice.md#from-the-open-calculation-to-principal-parts), now omitting new closures. These facts use the exterior projection on the local single-momentum complex, where a singleton joins an old word but never closes it.

At $q\le10$ there are at most five open words in $\mathcal N$. Each line quotient $\mathcal O(2p-18)$ at path count $p$ has negative degree. Hence
$$
 H^0(\mathcal F)
  =\ker\big(H^0(\mathcal F/\mathcal N)\longrightarrow H^1(\mathcal N)\big).
$$
Take a spatial highest multiplicity of type $\mu$. For an input of path count $p$ allowing the selected singleton species, eliminate its singletons by the lattice relation (2). An output of count $a$ with coefficient $c$ has polar part $c/(2t)^{p-a}$ in the chosen local frame. For each input include the polar parts after multiplication by $1,t,\ldots,t^{n-1}$, with $n$ its number of singleton factors. This exhausts all products by the local ring because no join eliminates fewer than one singleton. Take the rank with coordinates given by output word and negative power. This is the dimension of the corresponding stalk of $\mathcal F/\mathcal N$, since the kernel of the polar map consists precisely of regular sections of $\mathcal N$. The two roots on a fixed axis have the same dimension. All three axes are tested.

The rank of the connecting map is independently given by the [dual sections](lattice.md#dual-sections-and-the-exact-rank-test) with just open joins. The [rational computation](free-sections.py) uses the same word bases in both ranks. Totals count highest multiplicities, without dimensions of the spatial representations.
$$
\begin{array}{c|r|r|r}
 q&\text{principal parts per root}&\text{connecting rank}&
               \dim H^0\ \text{in multiplicities}\\\hline
 0,1&0&0&0\\
 2&1&6&0\\
 3&2&12&0\\
 4&4&24&0\\
 5&14&84&0\\
 6&20&120&0\\
 7&35&210&0\\
 8&86&516&0\\
 9&151&893&13\\
 10&258&1507&41
\end{array}
$$
For every surviving type at nine letters $\mu_1+\mu_2\le6$. At ten letters $\mu_1+\mu_2\le8$. See the [individual ranks](free-sections.log). In particular the torsion-free sheaf need not have zero sections at those two letter counts.

## Application to the vector restrictions

Sections of a filtered sheaf have associated terms injecting into the sections of the graded sheaf, by left exactness. The same assertion holds for the torsion filtration. Thus the preceding upper bounds suffice. The torsion-free contribution at a relative restriction on $j$ quadratics with $n=s+r<5$ needs
$$
               9(5-n)\le q+s+3r+2j=Q-n+2j.
$$
This follows by transferring the vector outputs to the target and removing the $n$ horizontal strips from the current potentials. For $n=3$ the stronger condition is
$$
                  18\le\mu_1+\mu_2+s+2r+2j .
$$
Here $\mu$ is the spatial type of the open words. The second estimate uses at most two boxes per four-form potential in the first two rows.

* At $Q=16,j=3$ there must be at least three currents. Since $q\ge9$ is necessary and $q$ is even, the only possibility is $q=10,s=3,r=0$. Its first two rows give at most $8+3+6=17$.
* At $Q=15,j=4$ again at least three currents are needed. The only possibility is $q=9,s=3,r=0$, giving at most $6+3+8=17$.
* The scalar at $Q=16$ and the single quadratic at $Q=15$ are excluded by the same inequalities.
* At $Q=14$ consider all passive transport positions through five vectors. In relative degree $j\le5$ their Lie weight $e$ is at most seven by the [passive list through degree four](passive.md) and the [degree-five calculation](fifth.md). A scalar has $e=0$. If $q\ge9$, at most two current strips occur. The first $n$ rows of the whole passive coefficient have size at most $9n+j$ by the vector outputs. The remaining rows have size at most $14-n$ by interlacing. Thus $45-e\le14+8n+j\le35$, impossible.

These exclusions hold before using any physical permutation symmetry on the torsion-free sections. In the physical component there is also [no torsion at even open count](root-torsion.md#permutation-sign). Hence at $Q=16,14$ the stated exclusions apply to the actual sections. At $Q=15$ the torsion still needs a separate analysis.

Run
~~~sh
python3 -IB free-sections.py | cmp - free-sections.log
~~~
