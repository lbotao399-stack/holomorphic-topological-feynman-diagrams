from pathlib import Path
import json
import hashlib
from fractions import Fraction

HERE=Path(__file__).resolve().parents[1]
SIX=HERE.parents[1]/"explore/five-d-cs-costello/order-six"
TABLE=HERE/"sections/six_table.tex"


def frac(a):
    a=Fraction(a)
    if a.denominator==1:
        return str(a.numerator)
    return ("-" if a<0 else "")+r"\frac{%d}{%d}"%(abs(a.numerator),a.denominator)


def table(rows):
    parts=[r"""\begin{table}[!htb]
\centering
\caption{The coefficients of \eqref{eq:twenty}. Add the two lines
at each rank, multiplying the second by $\pi^2$. The constant
rank row includes $k_6(0)$.}\label{tab:twenty}
\small
\setlength{\tabcolsep}{3pt}
\renewcommand{\arraystretch}{2.05}
\begin{tabular}{@{}ccrrrr@{}}
\toprule
$d$ & factor & $\alpha_d$ & $\beta_d$ & $\gamma_d$ & $\sigma_d$\\
\midrule"""]
    for d,row in enumerate(rows):
        for i,fac in enumerate(("1",r"\pi^2")):
            parts.append(" & ".join([str(d) if i==0 else "", "$"+fac+"$"]+
                         ["$"+frac(e[i])+"$" for e in row])+r"\\")
        if d<6:
            parts.append(r"\cmidrule(lr){2-6}")
    parts.append(r"""\bottomrule
\end{tabular}
\end{table}""")
    return "\n".join(parts)+"\n"


def check():
    source=SIX/"tensor/components.json"
    a=json.loads(source.read_text())["rows"]
    assert len(a)==7 and all(len(t)==4 and all(len(pair)==2 for pair in t) for t in a)
    for i in range(2):
        f=lambda d,j: Fraction(a[d][j][i])
        assert all(f(0,j)+f(1,j)==0 for j in range(3))
        assert f(0,3)==0 and f(1,3)==6*f(2,3)
    assert TABLE.read_text()==table(a)
    return {"rational_entries":56,"independent_coordinates":23,
            "undetermined_powers":[2,4,6],
            "source_sha256":hashlib.sha256(source.read_bytes()).hexdigest(),
            "table_sha256":hashlib.sha256(TABLE.read_bytes()).hexdigest()}


if __name__=="__main__":
    print(json.dumps(check(),indent=2))
