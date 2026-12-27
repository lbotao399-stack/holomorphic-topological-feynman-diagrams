"""Compact echelon storage and transposed basis extraction for normal/five.cpp."""
from pathlib import Path
import os,subprocess,sys
src=Path(__file__).resolve().parents[1]/'normal/five.cpp'
code=src.read_text()
for old,new in (('vector<Row> arr;', 'vector<vector<unsigned short>> arr;'),
                ('x.resize(h);\n        swap(t, x);','t.assign(x.begin()+a, x.begin()+h);'),
                ('x[j] += t[j] * c;', 'x[j] += t[j-a] * c;')):
    assert old in code
    code=code.replace(old,new)
begin=code.index('    Elim el(c);')
end=code.index('    if (el.r != d) {',begin)
code=code[:begin]+'''
    const int tall = d + 12;
    Elim el(tall);
    vector<Col> good;
    struct Test { int s; Func f; };
    vector<Test> tests(tall * perms.size());
    int idx=0;
    for (int k=0;k<tall;k++) {
        Wave w(n);
        for (auto &q : perms) {
            Frame p{},u{};
            for (int i=0;i<n;i++) { p[i]=w.p[q[i]]; u[i]=w.u[q[i]]; }
            Test &test = tests[idx++];
            test.s=sign(q,n);
            test.f.fill(test.f.a,p,u,n);
        }
    }
    const int batch=64;
    for (int begin=0;begin<c && el.r<d;begin+=batch) {
        int stop=min(c,begin+batch);
        vector<Row> values(stop-begin,Row(tall));
        int j=0;
        for (int k=0;k<tall;k++) {
            for (int z=0;z<perms.size();z++) {
                auto &test=tests[j++];
                for (int t=begin;t<stop;t++)
                    values[t-begin][k]+=test.s * test.f.evaluate(cols[t]);
            }
        }
        for(int t=begin;t<stop && el.r<d;t++) {
            auto &x=values[t-begin];
            for (auto &v:x) v=md(v);
            if (el.add(x)>=0) good.push_back(std::move(cols[t]));
        }
    }
''' +code[end:]
dest=Path(__file__).resolve().with_name('compact.cpp')
if not dest.exists() or dest.read_text()!=code: dest.write_text(code)
for prime in map(int,sys.argv[1:]):
    assert prime in (1009,1013)
    subprocess.run(['c++','-O3','-std=c++20',f'-DPRIME={prime}',str(dest),'-o',str(dest.with_name(f'compact{prime}'))],check=True)
