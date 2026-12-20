# External use of the marked product

The original [D criterion](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/c62b24b/subject/SCORE.md) already counts Li, Liu and Chang (LLC), [2611.24160](https://arxiv.org/abs/2611.24160). The new evidence concerns use of its [Leibniz rule](../../../sources/LLC_main.tex#L2842-L2855) by other authors.

| Source | Attribution | Use |
|---|---|---|
| Kibe, van Leuven and Mathieson, [§2.4](https://arxiv.org/pdf/2612.11948v1#page=13) | (2.36)–(2.37) cite [65] for the marked-edge corrections and the derivation identity on arbitrary operators. | [§3.2](https://arxiv.org/pdf/2612.11948v1#page=17), (3.6) applies (2.36) to a partially closed series. Acting with the supercharge and invoking (2.37) gives (3.7), lowering the induction order by one. A product defined only on cohomology would not suffice for this step. |
| Kim and Park, [p. 6](https://arxiv.org/pdf/2612.27358v1#page=7) | [23] supplies the quantum product. | Accepting the completion, the authors reduce the remaining question about a product to exactness. The completion is an input to their argument. |

The first use directly identifies the equations being applied. The authors also construct a sphere product on closed inputs. An independent AI review checked both uses against the versioned pages and references. This establishes external use of LLC's results. It supplies no evidence of software use, posting of the other manuscripts, journal acceptance or a human referee report.

## Replay

The [check](citations.py) verifies the PDF hashes and ordered passages, including the reference numbers on [p. 44](https://arxiv.org/pdf/2612.11948v1#page=45) and [p. 18](https://arxiv.org/pdf/2612.27358v1#page=19). Read the linked equations for the inference. Use Python 3 and Poppler in this directory.

```sh
d=$(mktemp -d)
for id in 2612.11948v1 2612.27358v1
do
  curl -fsSL "https://arxiv.org/pdf/$id" -o "$d/$id.pdf"
done
python3 citations.py "$d" | cmp - citations.log
```
