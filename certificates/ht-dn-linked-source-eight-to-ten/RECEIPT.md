# Exact historical receipts, compact summary

Late stage: all 128 actual DG(9) and V endpoint guards passed;
128 V+, 256 V−, 128 V′− leaves. Original frozen run log SHA256
2ffbc72c82bae88831e1199e3d5199d4566d4afb099195472910f3542519c126.
That original full launcher subsequently returned exit1 at the
first middle straddle. The late proof is independent and the
unsuccessful middle is discarded.

Repaired middle only: manifest passed, exit0, elapsed 13.429s,
cap 512MiB/25+1s, 11,946 visits and 6,741 exact accepted leaves:
1,960 J+, 3,602 J−, 1,179 DJ−. Successful log SHA256
d7e89e0190e889b7e487505e8a398ba7efa3b8b0197bd126bd4b816eb21c1269.
Exit receipt SHA256
19eaf43821a7660ec323a87c8457bf74823beb296c39f5e01aa8a683aa50f061.

No new test was executed to package these stages.
