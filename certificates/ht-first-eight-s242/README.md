# Strict ordering of the first eight mixed crossings from count 242

On the same shared direct36 parameter box of radius 10^-9 and the established physical exterior ball of radius 10^-1089, all eight crossings with one common integer high count s>=242 are transverse. They are in strict order in both gauge and common raw source.

1. The earlier signed high-axis bound y_H<z+73/(6s) is valid for s>=240. At s=242 its certified upper estimate is below 3.9132. The new exact early-axis continuation covers [3.913,3.9132], joining the previous cover on the closed endpoint.
2. The exact shared fixed-entry cap Xi(r,z)<A+123/100 for r=7,8 yields the actual detuning bounds 123/(100(s-14)) and 123/(100(s-16)). For s>=242 they lie in the two enlarged paired exact strips, respectively [0,5/924] and [0,5/916]. The already certified first-six signs use fixed-low boxes, and actual detuning <19/904 still lies in both.
3. The paired rates are <57/10 and <99/20. Subtracting their respective strict maximal losses from the fixed-gauge gaps yields early gap bounds 133/950000 and 423/2825000 at s=242, valid also at every larger s. The strict neighboring gauge gaps exceed 19/(2375000s) and 423/(49437500s); the raw-source gaps exceed 57/475000 and 1269/9887500, respectively.

Run each paired checker in its own directory with `python3 -B check.py 1/1000000000 central`, then the `edges` and `interior` modes. Run each cap or axis checker with `python3 -B check.py 1/1000000000`. All eight independent runs exited zero and reproduced the author output byte for byte. This is a crossing order, not a period comparison or a certificate below count 242. The phase and shared exterior controls are those linked in [the preceding first-eight packet](../ht-first-eight-s250/README.md).
