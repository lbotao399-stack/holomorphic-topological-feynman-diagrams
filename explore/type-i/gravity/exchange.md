# The null direction is a canonical variation

Use the primary fields of [Costello–Williams (37)–(44)](https://arxiv.org/pdf/2110.14616v1#page=12) and the column order of [the exchange test](shuffle.py). Restrict the final six-field equation to $\mu,A$, with the open colours on one fixed line. For the two $\eta$ inputs denote their dual closed two-forms by $B_e,B_f$, with momenta $q_e,q_f$. For the two $\mu$ inputs use vectors $X,Y$ with momenta $q_X,q_Y$. A dot is the evaluation of a momentum on a vector.

Take the polarized quartic generator
$$
   B_e\wedge B_f\wedge q_X
    \big((X\cdot q_e)(Y\cdot q_e)-(X\cdot q_f)(Y\cdot q_f)\big).
$$
It is local. The three derivatives give weight $2+2+4+4+3=15$, and the length is $1+1+3+3=8$, the gauge degree at order three. Exchange of the two forms changes the sign in parentheses. Exchange of the two vectors changes the wedge sign because $q_e\wedge B_e=q_f\wedge B_f=0$ and the four momenta sum to zero. In a coordinate frame use $q_e=e^1,q_f=e^2,q_X=e^3$, $B_e=e^1\wedge e^4,B_f=e^2\wedge e^5$, $X=e_1,Y=e_1-e_3$. The volume coefficient is $-1$.

Insert the two-open cubic current in the second two-form slot, stripping its colour and overall coefficient. Thus $B_f=p_i\wedge p_j$, $q_f=p_i+p_j$ for the two input momenta. The wedge equals $B_e\wedge q_X\wedge q_Y\wedge p_i$ by conservation. Write $a_{Xi}=X\cdot p_i$ and $a_{XY}=X\cdot q_Y$, and likewise for $Y$. By divergence the parenthesis becomes
$$
   a_{XY}a_{YX}+a_{XY}(a_{Yi}+a_{Yj})+a_{YX}(a_{Xi}+a_{Xj}).
$$
These are the orbit sums with representatives $(1,0)$ and $(1,2)$. Inserting the gravitational current instead multiplies this expression by $a_{ij}a_{ji}$ and the relative cubic coefficient. Sum over its unordered pairs in the four vector inputs. A monomial with a unique reciprocal pair and a chain of length two occurs once. A monomial with two reciprocal pairs occurs twice. This gives the orbit $(1,0,0,2)$ plus twice $(1,0,3,2)$.

With the relative cubic coefficient absorbed as in the two insertion maps in [shuffle.py](shuffle.py), the image is exactly
$$
                       (0,1,1,0,0,0,0,1,2,0,0).
$$
In unscaled polarized columns the last two nonzero entries carry the gravitational-to-gauge cubic ratio. In the six-field projection a second substitution vanishes because it replaces both antisymmetric two-form slots by the same even current. Other terms in the canonical variation can still contain two $\eta$ fields and lie outside this projection.

[Independent test](exchange.py) evaluates all $3^2+3^4$ multilinear coefficients, then gives an independent ten-row minor on conserving waves and checks the six-cycle detector. The nonzero minor and the canonical relation give rank ten. Run `python3 -IB exchange.py | cmp - exchange.log` with SymPy.

Independent AI calculation by Codex m5_sign_audit, 2026-12-21.
