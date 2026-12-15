"""Turn references to labels that the core paper no longer defines into \\Uref links to the unified paper.
Run after a build (needs main.aux). Prints the conversions per file."""
import re, glob, sys
defined = set(re.findall(r'\\newlabel\{([^}@]*)\}', open('main.aux', errors='ignore').read()))
uni = set(re.findall(r'\\csname U@([^\\]*)\\endcsname', open('macros/u_refs.tex').read()))
TYPE = r'(?:(?:Theorems?|Propositions?|Lemmas?|Corollar(?:y|ies)|Calculations?|Definitions?|Axioms?|Figures?|Tables?|Sections?|Appendix|Steps?|Thm\.|Prop\.|Lem\.|Cor\.|Calc\.|Def\.|Ax\.|Fig\.|Tab\.)(?:~|\s+)|\\S\s*~?)?'
pat = re.compile(TYPE + r'\\(eq)?ref\{([^}]*)\}')
files = sys.argv[1:] or sorted(glob.glob('sections/s*.tex'))
missing = set()
for f in files:
    s = open(f).read(); n = 0
    def rep(m):
        global n
        lab = m.group(2)
        if lab in defined:
            return m.group(0)
        if lab in uni:
            n += 1
            return '\\Uref{%s}' % lab
        missing.add(lab)
        return m.group(0)
    t = pat.sub(rep, s)
    if t != s:
        open(f, 'w').write(t)
    if n:
        print(f, n)
print('undefined and not in unified:', sorted(missing))
