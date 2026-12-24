# Six further exact transverse angular sign changes

For the fixed reciprocal endpoint \(J(0)\), take the rational Perron angular chart and normalize each indicated positive four-tuple by its sum. The same exact integer Taylor coefficient/Descartes construction as in [the original angular path](J0_ONE_TRANSVERSE_ANGULAR_SIGN_CHANGE.md) gives one simple positive zero on each of the following rays. The table is about the pointwise physical angular density before integrating over the simplex.

| angular ratios | bracket for \(T\) | sign after the unique zero |
| --- | --- | --- |
| \((1,T,2,1)\) | \((1102,1103)\) | positive |
| \((2,T,1,1)\) | \((1437,1438)\) | positive |
| \((1,T,1,2)\) | \((874,875)\) | positive |
| \((1,1,T,1)\) | \((2253,2254)\) | positive |
| \((1,1,1,T)\) | \((630,631)\) | positive |
| \((T,1,1,1)\) | \((1/1024,5/4096)\) | negative |

Each zero is transverse and the sign before it is the opposite of the sign after it. This is not a global classification of the three-dimensional angular sign surface and does not fix the total integrated \(J(0)\) sign. Run `python check-J0-six-deformed-rays.py AFFINE MANIFEST SIGNED_GRID < STREAM` using the [pinned signed grid](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/0fa55bc802903cae4458b06036078d0ab9428611/explore/ht-frontiers/physical_even_path_obstructions/n10_complete_positive_widths/signed_grid.cjs) and separately held determinant/layer inputs. Independent exact replay passed all six rays.
