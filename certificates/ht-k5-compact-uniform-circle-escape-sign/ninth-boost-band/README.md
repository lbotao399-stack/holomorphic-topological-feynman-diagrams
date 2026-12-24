# Strict negative fixed-shape K5 mean on the ninth boost panel

The fixed rational shape and signed mode-one observable match the [eighth panel](../eighth-boost-band/README.md). On the full closed interval [85656080/128702801, 985263601/1372684090], its two-angle mean with the common phase included lies in

    [-115712435235021534, -75228142811621276] / 2^96.

The nine adjacent panels give strict negativity throughout [0, 985263601/1372684090]. This does not determine each orientation's sign or the sign after Haar boost integration.

Replay with `g++ -O3 -std=c++17 band.cpp -o check -lgmpxx -lgmp && ./check`. The isolated exact replay matched the author output byte for byte. SHA-256: source `a4ee1264fe720b44975a092b6ea5ff0590a9c118e81959bf373d194f2b4f3fa8`; full output `720c6db6c83c1f68f809e756703f9580223083c614119d4f6ba0a753d375b032`.
