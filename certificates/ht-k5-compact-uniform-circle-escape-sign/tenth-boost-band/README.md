# Strict negative fixed-shape K5 mean on the tenth boost panel

The fixed rational shape and signed mode-one observable match the [ninth panel](../ninth-boost-band/README.md). On the full closed interval [985263601/1372684090, 11225320100/14712104501], its two-angle mean with the common phase included lies in

    [-75288675595905760, -44642124278424803] / 2^96.

The ten adjacent panels give strict negativity throughout [0, 11225320100/14712104501]. This does not determine individual orientation signs or the sign after Haar boost integration.

Replay with `g++ -O3 -std=c++17 band.cpp -o check -lgmpxx -lgmp && ./check`. The isolated exact replay matched the author output byte for byte. SHA-256: source `6c5977b0f23919d5d2073f67a4d2f289380a5aa111a423cb8cd6087aa6ea9a6c`; full output `bca1fccde60d130e53ca47a01f58a3cdabc4d868aa3f94cda140f0cc05b899f2`.
