# Complete finite-width .08 certificate

**Theorem.** For the corrected physical four-terminal source ray and ordered separated pins, every \(1<b\le6/5\), \(0<t\le2/25\) has exactly two real roots; both lie at positive phase and are simple. There is no finite real discriminant or finite-part zero in this region. The endpoints \(b=1,t=0\) are excluded. In conjunction with the existing compactness and upper bracket theorem, the first real finite discriminant lies strictly above \(2/25\), not merely above \(1/25\). This does not classify phases beyond the region.

The [earlier full strip](../ht-four-terminal-t040/README.md) covers 0<t≤1/25. For the added layer the scaled density covers all 1<b≤26/25. Two independently replayed stress tiles plus the twenty remaining ratio tiles cover the rest. Direct source tests give a positive source witness on the full strip; the exact origin and finite-part signs use the [first-origin atlas](../ht-four-terminal-first-origin/README.md) and the established ordering of the small-q source and finite-part curves. On every shape slab both opposing negative weighted masses dominate all possible positive mass. After the two endpoint derivatives remove the finite-part counterterms, monotonic weights prove strict concavity of the normalized source for all real phase, not just positive phase.

Python 3, SymPy and NumPy are sufficient. Run the four short certificates, then the remaining twenty-tile exact worker:

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 scaled_source.py
python3 finite_source.py
python3 scaled_density.py
python3 finite_stress.py
python3 remaining20.py
python3 tiling_audit.py remaining20.log
~~~

The bundled twenty-tile receipt reports exact solver comparisons and a clean exit from the one capped run (411.792 seconds, 119408 KiB). The standalone tiling auditor independently checks that receipt's terminal status and exact closed rational coverage without duplicate interiors. The four short dependencies were independently executed after freezing, each exit zero; their logs are included. Decimal mass diagnostics are not used to choose signs in the proof. The physical coincident-pin faces remain excluded.
