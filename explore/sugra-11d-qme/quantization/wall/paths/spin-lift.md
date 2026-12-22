# Removing the Clifford cutoff at determinant order eight

In the [two-spinor lifting calculation](spin-kernel.md) the kernel in total degree twenty-one has zero cohomology also without the cutoff on $f=m-l$, for the full vector range. Here $2m$ counts the exterior ends and $l$ is the order in the second spinor momentum. The derivative weight is $40+h$ in vector degree $h$.

In particular take a degree-twenty cocycle of the actual exceptional algebra. Subtract the full order-zero differential of the [reflection-odd primitive](odd-six/README.md), extending it by projection on skew arguments. Include the change in the two-spinor component. Do the same for the reflection-even reduction to the free currents. Then with the [bulk adjustment](fifth.md#the-change-of-the-eighth-bulk-input) one can lift the resulting pure and two-spinor components to a pair $(P,Z)$ satisfying
$$
                         dP=0,\qquad d_S Z+\beta P=0
$$
in **all** formal Clifford grades. As before, the kinetic pairing and the spinor bracket are the prescribed ones. This uses no assertion about cocycles with four external spinors.

## The remaining highest types

The [extension to larger vector degree](spin-eight.md#extension-of-the-kernel-test) already treats $f\le5$. The [quotient with $m>8$](spin-kernel.md#the-graded-kernel) vanishes on the required gauge page by the same width test at every order, including $f\ge7$. At $m\le8$ we need only $(f,m,l)=(7,7,0),(7,8,1)$. The second resolution family is excluded by $q\ge17+m>19$. The first family has the following [possible distributions](spin-lift.log), in the order $1,2,\tau$ of the [symbol calculation](spin-kernel.md#the-first-family-symbol-differential). Suppress the common commuting factor $B_1^t$ and the momentum of order $l$. Write $H$ for a triple with labels $11$ and $D_{12},D_{\tau 1}$ for the two indicated doubletons in this paragraph. The closed two-form is listed separately.
$$
\begin{array}{cc|l|c}
m&h& \text{open factors}& \text{two-forms} \\ \hline
7&3& X_{11}^5 X_{12}^3 H^2 &1\\
7&4& X_{11}^5 X_{12}^3 H^2 D_{\tau 1} &0\\
7&4& X_{11}^5 X_{12}^2 H^2 D_{12} &0\\
7&5& X_{11}^5 X_{12}^3 H^2 &0\\
8&4& X_{11}^5 X_{12} H^3 &0
\end{array}
$$
Apply the [positive-order argument](spin-kernel.md#positive-symbol-orders) to the last row. The reduced head difference is at least $2m-1+t-10>0$, and the alternative $m=7$ there is absent. Thus no positive order remains.

## Eliminating the tails at three and five vectors

Write $b_i$ for the entries of $B_1$ and $\theta_i$ for the odd entries of $X_{12}$, $i=1,\ldots,5$ labelling first-jet directions. Factor off $X_{11}^5$ and keep the two triples and any current as spectators. At $h=3,5$ a remaining highest coefficient $F$ has degrees $t,3$ in $b,\theta$. The raising $\tau\mapsto2$ gives
$$
                    \theta_i\partial_{b_i} F=0 ,
$$
with the indicated derivative pairing of labels. All other paths in these rows have no $\tau$ labels.

Suppose $t>0$. In the first resolution differential test the coefficient with two $X_{12}$, one $D_{12}$, both triples, all five $X_{11}$, and $t-1$ copies of $B_1$. In this calculation write $D_{ij}$ for the commuting entries of the doubleton $D_{12}$, with $D_{ij}=-D_{ji}$. Use the [head-one and tail cap](spin-kernel.md#the-two-excess-two-cases) and project the output modulo lowerings. The only join giving this sector pairs the first label of $X_{12}$ with the tail of $B_1$. It leaves the other labels $2,1$ and contributes
$$
                  D_{ij}\partial_{\theta_i}\partial_{b_j} F .
$$
This is the same nonzero cap coefficient in every direction, with the exterior signs given by the left odd derivative. An unprojected insertion from the preceding symbol order adds $X_{22}$, absent here. This insertion represents the true Pieri projection up to a nonzero common scalar, since the second row is extended from one box to three. Indeed the tensor of the initial highest row filling and two second labels has nonzero projection, by alternating the enlarged columns with the original first labels. No other fresh pair is required to test its image in the highest quotient.

The only lowering into the indicated coefficient replaces a second head of an extra $X_{12}$ by a tail to create $B_1$. Replacing a first head to produce $X_{12}$ or $B_1$ would have to start with six $X_{11}$, and a $12$ doubleton cannot come from an $11$ doubleton, which is zero. Neither triple can have arisen by lowering. Thus for the tested coefficient to be zero on the insertion page one must have
$$
         D_{ij}\partial_{\theta_i}\partial_{b_j} F
                        = I W,\qquad I=b_i\partial_{\theta_i}
$$
for some coefficient $W$. All the signs and any constant scalar on the right may be included in $W$.

Apply $I$ and use $I^2=0$. Independence of the skew entries of $D$ gives
$$
         I(\partial_{\theta_i}\partial_{b_j}
              -\partial_{\theta_j}\partial_{b_i})F=0 .
$$
Contract the $j$ label with $b_j$. In the second term this gives $I^2\partial_{b_i} F=0$. In the first it gives $t I\partial_{\theta_i} F=0$. Hence every odd derivative of $IF$ vanishes. Since $IF$ has exterior degree two it is zero. The anticommutator of $I$ and $\theta_i\partial_{b_i}$ acts on $F$ by $t+3$, so $F=0$.

At $t=0$ and three vectors the initial width is at most $1+1+2+1+3=8$ before the four horizontal strips of the current and vectors. They cannot reach width eleven in all five rows. Thus only four and five vectors need transport tests.

## Transport and the lift

At four vectors include both distributions with all their horizontal strips, without using any further relations. The [four-vector test](spin-kernel.md#four-arguments) gives 194 nonempty sectors with relative dimension and outgoing rank both 23682 in total. The extra product of a linear degree-three class with relative degree one is absent since the first required vector entry is at least five before the relative cuts.

At five vectors the coefficient before the $X_{12}$ column is $(\det E)\otimes\Lambda^2(\Lambda^3 E)=S_{(3,3,2,2,1)}E$. Add a column of length three. Each resulting vector weight has five positive entries. The [five-vector test](spin-six.md#the-error-in-the-two-spinor-equation) gives
$$
\begin{array}{c|rr}
\text{weight}&\text{dimension}&\text{outgoing rank modulo }1009\\ \hline
(6,5,5,5,5)&52&52\\
(6,6,5,5,4)&392&392\\
(7,5,5,5,4)&648&648\\
(6,6,6,4,4)&399&399\\
(7,6,5,4,4)&2365&2365
\end{array}
$$
All ranks and dimensions are checked [sector by sector](spin-lift.py). The filtered comparison of the [original lift](spin-kernel.md#returning-to-the-filtered-equation) now removes the kernel error at every vector degree, finishing the proof.

~~~sh
python3 -IB spin-lift.py | cmp - spin-lift.log
~~~
