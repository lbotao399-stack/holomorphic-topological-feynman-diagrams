# Manuscript Writing & Quantitative Scoring Suite (`article-write-and-score`)

This directory houses the self-contained 24-axis 1000-point manuscript scoring engine (`scripts/score_article.py`) and 100-point article-agnostic strict reader/handbook audit (`scripts/strict_audit.py`), together with the bidirectional notation ledger (`references/zettelkasten-notation-ledger.md`), comment evolution log (`references/comment-evolution-log.md`), skill specification (`SKILL.md`), and the story specification (`story.json`) for the 63-page program reference handbook in `notes/lecture-monograph/`.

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
