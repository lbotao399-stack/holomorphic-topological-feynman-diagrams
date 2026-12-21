# Signed-density lower bridge to b=26/25

For the actual corrected separated source, every physical pin with 26/25≤b≤53/50 and 0<t≤1/200 has exactly two real roots, both positive and simple, one in (0,18) and one above 18. Thus there are no finite folds. Adjacent exact certificates extend this root count continuously through b=6/5 at t≤1/200, without imposing the same separating phase in every ratio band. Below b=26/25 the gap to the near-one wedge remains open.

The exact sign checks give C<0 and, with the physical two-turn density bound, confine any positive density to [.945,.987]. In each of four closed b tiles, the exact upper bound on the entire positive mass of (1−x)^2ρ is <8.389e−6. The left negative mass on [.85,.90] exceeds .0011745 and the right negative mass on [.987,.9995] exceeds 1.0966e−5. The latter interval is evaluated in three independently subdivided pieces. Comparing the monotone Laplace weight against the appropriate negative slab gives strict negativity of G″ at every real phase, by the same signed-mass lemma as the adjacent collar. The previous coarse right witness [.989,.997] gave an inconclusive first-panel comparison P≤7.136e−6 vs N_R≥6.224e−6; that is not a positive density-sign or fold result. The enlarged right witness resolves it on the unchanged b,t rectangle.

The exact raw angular checker on the full new box gives F_s(0)<−6.038 and F_s(18)>6942329 in its positive normalization. The absolute source truncation enclosure is <5.156e−11 (the exp(18) bound is enlarged from the earlier ξ=12 replay). Together with the two negative far tails and strict global concavity this proves both simple positive roots. Physical t=0, C=0, and b<26/25 are not included.

Both independent exact author checks EXIT0 in a single low-priority serial execution. Analytical dependencies: corrected physical endpoint-subtracted density, exact two-turn bound and signed mass domination.


Independent exact replay: `python source.py` and `python transport.py` (Python 3, SymPy, NumPy). The bundled .ok files are the independent cold outputs. The joining upper rectangle appears in [the transport strip](../transport_join_b1060/README.md). The combined strip has exactly two positive simple roots, but the uniform finite witness changes from phase 18 to phase 12 at the adjacent proof, so no common witness at phase 12 is asserted for the lower box.
