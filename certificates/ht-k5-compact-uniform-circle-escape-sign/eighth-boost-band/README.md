# Strict negative fixed-shape K5 mean on the eighth boost panel

The fixed rational shape and signed mode-one observable are unchanged from the [seventh panel](../seventh-boost-band/README.md). Across the full closed interval [7352101/12135070, 85656080/128702801], the two-angle-averaged observable with its common phase included lies in

    [-160991526566050555, -115651246039955230] / 2^96.

The eight adjacent panels give strict negativity throughout [0, 85656080/128702801]. This does not determine the sign at each orientation or after the remaining Haar boost integration.

Replay: `g++ -O3 -std=c++17 band.cpp -o check -lgmpxx -lgmp && ./check`. The clean replay matched the author receipt byte for byte. SHA-256: source `2548090bdd3803c962544b165b632853510cf62f52fce964b5a6ebc4351ae395`; full output `31524f69b9300fc482cb1efab84b023619bcf297da1f937c729f80dc6083b9d9`.
