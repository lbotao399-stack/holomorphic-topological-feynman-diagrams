# Exact Multi-Loop Feynman Diagrams of Twisted Supersymmetric and Holomorphic–Topological Theories

[Paper](main.pdf) · [Changes in blue](deliverables/00_HT_Feynman_Core_Improved_Blue.pdf) · [Standalone chapters](deliverables/chapters/) · [Chapters in blue](deliverables/chapters-blue/) · [Review](review/)

The 24 sections develop the electrical-network formula for local diagrams and apply it to gauge theory, supergravity, holography and defects. The tables in §§23–24 distinguish the results from the open calculations. Appendix A gives a worked orientation check and the notation index. References marked [U] point to the [companion volume](../../unified/main.pdf).

## Building the paper

Run from this directory with Python 3, a current TeX Live installation and latexmk.

~~~sh
./build.sh --master
./build.sh
~~~

The first command builds the master. The second also builds the 11 standalone chapters. Keep the chapters beside their parent file at `deliverables/00_HT_Feynman_Core_Improved.pdf` in the supplied directory structure for cross-chapter links. The build reads the edited sources directly.

The blue review PDFs are separate from the publication build. To compare a new revision with a saved pdfTeX edition, install PyMuPDF and Git and run the following command with the earlier PDF as the first argument.

~~~sh
python3 mark_revisions.py earlier.pdf main.pdf revision.pdf
~~~
