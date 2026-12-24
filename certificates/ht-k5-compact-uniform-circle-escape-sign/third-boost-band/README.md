# Strict K5 mode-one mean through the third abutting boost panel

The exact signed, two-angle-averaged mean of the same fixed rational disk shape is strictly negative over the closed band 20/101 <= tau <= 301/1030. Its phase-included directed enclosure is

    [-441873356295551578,-316183374624471539] / 2^96.

It adjoins the [second band](../second-boost-band/README.md), proving the mean's negativity across the entire connected boost interval [0,301/1030]. This is not negativity of every individual orientation, other shapes or the remaining radial integral.

The affine Chebyshev coordinate is v=(1−tau)/(1+tau)=(810/1331)(1+x/10). The same forty-node E3 interpolation proof and 256 between-node interval checks are used. With actual real boost radius below 1074530/1256051, the normalized Poisson factors are less than 7; the two-anchor pair estimate keeps each weighted row bound valid. The outer annulus Rz=9/8 has denominator factor at most 726084/188819, and Nz=512. The inner annulus Rw=5/4 has factor 996/245 with Nw=256. The exact sum of angle aliases is widened outwards before interpolation; the uniform E3 remainder is then included separately.

Build with `g++ -O3 -std=c++17 band.cpp -lgmpxx -lgmp -o check` and run `./check > replay.log`. The independent clean replay returned exit zero and matched the entire node and continuum log byte for byte, SHA-256 `7e1f3e6bc6e6a8bfb6b6039cc0ec2be95450456830558a55dde428c5b44a6e54`.
