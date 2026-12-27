from pathlib import Path
import subprocess, sys

here = Path(__file__).resolve().parent
src = (here.parents[1] / "compact.cpp").read_text()
src = src.replace("    assert(n > 0", "     gen.seed(734);assert(n > 0")

src = src.replace("int main() {", '#include "extra.h"\nint main() {').replace(
    "    Elim el(d);",
    """
    int size=0,extra=0,u;string fname;
    cin >> size >> fname >> u;
    vector<Ext> inputs(u);
    for(auto &X:inputs){
      X.read(n,h,d+extra);
      extra+=X.K*X.g;
    }
    Elim el(d+extra);""",
)
src = src.replace(
    "rep < rows && el.r < goal && lost <= 6",
    "rep < rows + extra + 8 && el.r < goal+extra && lost <= 8",
)
src = src.replace("Row r(d);", "Row r(d+extra);")
src = src.replace(
    "        for (auto &v : r)",
    "        for(auto &X:inputs) X.evaluate(w,m,n,h,r);\n        for (auto &v : r)",
)
src = src.replace(
    '    cout << n << " " << d << " " << el.r << endl;',
    """
    int rk=0;
    for(int j=0;j<d;j++)rk+=!el.arr[j].empty();
    cout<<n<<" "<<d<<" "<<rk<<" "<<extra<<" "<<el.r-rk<<"\\n";
    for (int j=d;j<d+extra;j++)if(!el.arr[j].empty()){
      for(int i=d;i<d+extra;i++)cout<<(i<j||i>=el.end[j]?0:el.arr[j][i-j])<<" ";
      cout<<"\\n";
    }
    storecycles(slots,el,d,size,fname);
    cout<<flush;
""",
)
Path("column.cpp").write_text(src)
for prime in sys.argv[1:]:
    subprocess.run(
        [
            "c++",
            "-O3",
            "-std=c++20",
            "-DPRIME=" + prime,
            "-I",
            str(here),
            "column.cpp",
            "-o",
            "column" + prime,
        ],
        check=True,
    )
