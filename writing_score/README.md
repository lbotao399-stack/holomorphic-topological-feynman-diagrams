# Manuscript Writing & Quantitative Scoring Suite (`article-write-and-score`)

This directory houses the self-contained 24-axis 1000-point manuscript scoring engine (`scripts/score_article.py`) and 100-point article-agnostic strict reader/handbook audit (`scripts/strict_audit.py`), together with the bidirectional notation ledger (`references/zettelkasten-notation-ledger.md`), comment evolution log (`references/comment-evolution-log.md`), skill specification (`SKILL.md`), and the story specification (`story.json`) for the 64-page program reference handbook in `notes/lecture-monograph/`.

## Replay on the Program Reference Handbook

```bash
python3 writing_score/scripts/score_article.py \
  notes/lecture-monograph/holomorphic_twist_monograph.tex \
  --signature euclidean --missing-bg bv,costello,twist,sdr

python3 writing_score/scripts/strict_audit.py \
  notes/lecture-monograph/holomorphic_twist_monograph.tex \
  --story notes/lecture-monograph/story.json \
  --math-files sec3_ward_bmhv_cs \
  --skip-files appendix_conventions,appendix_periods_errata,references_bib
```

## Replay on the 24-section core paper

The [paper](../papers/core/improved/main.pdf) uses the [core story](core/story.json). The general writing rubric and the strict audit both read the entire manuscript. Run from the repository root.

~~~sh
(
  cd papers/core/improved
  ./build.sh
  python3 ../../../writing_score/scripts/score_article.py main.tex --profile general --story story.json
  python3 ../../../writing_score/scripts/strict_audit.py main.tex --story story.json
  python3 review/check_pdfs.py ../../..
)
~~~

The last command uses PyMuPDF. The [review record](../papers/core/improved/review/) separates the automated score from the independent scientific checks and their limits.
