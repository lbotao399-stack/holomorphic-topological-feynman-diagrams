# Exact ordinary MZV evaluation of the first logged six-star universal moment

With \(F=4iD(z)\), \(s=z-\bar z\), \(X=\log|z|^2\), \(Y=\log|z-1|^2\), and descending-index \(\zeta(n_1,\ldots,n_d)=\sum_{k_1>\cdots>k_d\ge1}k_1^{-n_1}\cdots k_d^{-n_d}\), the moment is
\[
 \boxed{\displaystyle
 \mathcal B_{1,1,0}=-\frac12\int_{\mathbb C}
 \frac{F^4(X^2-XY+Y^2)}{s^2}\frac{d^2 z}{\pi}
 =\frac{685152}{7}\zeta(10)-82296\zeta(3)\zeta(7)
  +\frac{13392}{7}\zeta(5)^2-\frac{81216}{7}\zeta(7,3).}
\]
This is an exact table-based evaluation in ordinary MZVs. In particular it is not a fitted integer relation or an irrationality claim. The unlogged companion moment \(\mathcal B_{2,0,0}\) is not evaluated by this result.

## Replay chain and exact conventions

1. The [positive-cone note](LOGGED_STAR_POSITIVE_CONE.md) gives the fully normalized Fourier form, using both plane halves and inversion, and then a singlet-multiplicity sum verified against the signed Fourier coefficients. Its parity-free five-cube transformation gives geometric factors with positive coefficients. The [ordered-triangle note](LOGGED_STAR_LEVEL_TWO.md) gives its exact two-fold reduction and hyperlogarithm recursion. The highest moving letter \(1/A^2\) only enters through \(\operatorname{Li}_{n+1}(AB)\) with \(n\ge2\); after shuffle a word containing such a letter can never have this letter first. Consequently after the diagonal integration by parts the outer rational prefactors are exactly \(1/A\) (derivative first letter \(0\) or the \(B=0\) boundary) or \(1/(A-1)\) (derivative first letter \(1/A\)), giving the homogeneous formal Euler-word result at weight ten.
2. The script `period_six_star_logged_euler_word_replay.py` constructs 751 nonzero rational terms, each a product of an ordinary endpoint word and a level-two endpoint word. Its sorted JSON transcript SHA-256 is `b2d7497971b8ca2e0ac96218d4abbd031e90c0a9e608cf561cb7c9e22aa03e0a`. The first \(\log 2\) coaction cut also cancels word by word after flattening and is checked separately, though it is not the MZV reduction used in the proof.
3. To descend, shuffle the endpoint products into one weight-ten word per term. Use the \(G\)-kernel \(dt/(t-a)\), first letter closest to the upper endpoint. Remove leading 1 and trailing 0 using \(G(1;1)_{\rm reg}=G(0;1)=0\) and the shuffle product. Explicitly if a leading 1 is present, shuffle a single 1 with the word obtained by deleting the first letter; if a trailing 0 is present, shuffle the shortened word with one 0. The target appears with its positive multiplicity, and the other terms have fewer consecutive bad endpoint letters of the corresponding type. Solve for the target and repeat. This matches the tangential convention and uses only shuffle identities.
4. The [Data Mine conventions](https://www.nikhef.nl/~form/datamine/conventions/conventions.html) use the harmonic-polylogarithm kernel \(dt/(1-t)\) for the letter \(+1\), \(dt/(1+t)\) for \(-1\), and \(dt/t\) for 0. Thus each weight-ten finite \(G\) integral is \((-1)^{\#1}\) times the table's harmonic value. For ordinary zeta values, separately \(\zeta(n_1,\ldots,n_d)=(-1)^d G(0^{n_1-1}1\cdots0^{n_d-1}1;1)\) in descending convention. The controls \(\zeta(2)^5=(385/32)\zeta(10)\) and \(\zeta(3,1)\zeta(6)=\zeta(4)\zeta(6)/4\) test ordinary single and depth-two conventions in the same weight-ten table.
5. The published [Blümlein–Broadhurst–Vermaseren rational all-depth table](https://www.nikhef.nl/~form/datamine/alternating/rational/alldepth/alldepth.html), accompanying [The Multiple Zeta Value Data Mine](https://arxiv.org/abs/0907.2557), is [alt10.prc.bz2](https://www.nikhef.nl/~form/datamine/alternating/rational/alldepth/alt10.prc.bz2), bzip2 compressed FORM procedure (7,685,893 bytes, SHA-256 `92e979783cb5b317e8fd2a7948672bd1beb5f9a76f0e7f6c4bb1de4b384e6423`). The replay parses 26,244 finite rows. A table monomial is only treated as a formal coordinate, so its variable names do not require separate decoding. The mapped target has five nonzero table coordinates. Express seven ordinary candidate values in the same table; exact rational column elimination, verifying that every residual table coordinate is zero, produces
\[
\begin{array}{c|rrrrrrr}
 &\zeta(10)&\zeta(3)\zeta(7)&\zeta(5)^2&\zeta(2)\zeta(3)\zeta(5)
 &\zeta(2)^2\zeta(3)^2&\zeta(2)\zeta(5,3)&\zeta(7,3)\\
 \hline
 \mathcal B_{1,1,0}&685152/7&-82296&13392/7&0&0&0&-81216/7
\end{array}
\]
No claim of numerical independence of the candidates is required: matching formal coordinates establishes the identity.

The [ordinary-MZV replay](period_six_star_logged_ordinary_mzv_replay.py) independently verified the authenticated table and all residual coordinates. Place both scripts together and run it with the path to the authentic compressed table as sole optional positional argument; without an argument it retrieves the same public table using eight bounded HTTPS ranges and verifies the full hash before decompressing (no FORM installation required). It uses exact rational arithmetic for every symbolic operation and coefficients.

## Independent numerical controls

The Euler vector evaluates to \(185.14271065029152\) by Chen composition at \(1/2\), using ordinary Taylor/log series for the two path pieces (double precision); independent direct plane Gauss integration previously gave \(185.1427106500198\). Direct numerical evaluation of the displayed ordinary MZV formula at high working precision yields \(185.14271065001745449051135171451590459\). Its independent, fully rational enclosure is
\[
 185.1427106500174531461
 \ \le \mathcal B_{1,1,0} \ \le\
 185.1427106500174565009 .
\]
This enclosure needs no numerical polylogarithms. For ordinary \(\zeta(s)\), use the Euler transform of the alternating eta series: the \(k\)-th forward finite difference of \((j+1)^{-s}\) with alternating signs lies in \([0,1]\), by its Laplace integral with factor \((1-e^{-t})^k\). After \(K=80\) terms, the positive eta tail is at most \(2^{-80}\); divide by \(1-2^{1-s}\). For \(\zeta(7,3)\), take the strict double sum through largest index \(N=1024\); its positive tail is at most \(\zeta(3)/(6N^6)<1/(3N^6)\). Combine intervals with the explicit signed coefficients, then round the rational endpoints outwards.
