"""Sparse input to a compact right-echelon worker, projecting the last columns."""

from pathlib import Path
import subprocess

here = Path(__file__).resolve().parent


def compile_fast(prime):
    code = (here.parent / "compact.cpp").read_text().split("struct Wave")[0]
    code += r"""
int main(){
  ios::sync_with_stdio(false);cin.tie(nullptr);
  for(int i=1;i<P;i++)for(int j=1;j<P;j++)if(i*j%P==1)inv[i]=j;
  int n,k,m;
  while(cin>>n>>k>>m){
    Elim E(n+k);
    for(int i=0;i<m;i++){
      int size;cin>>size;Row x(n+k,0);
      for(int z=0;z<size;z++){
        int j,c;cin>>j>>c;
        assert(j>=0 && j<n+k && c>=0 && c<P);x[j]=c;
      }
      E.add(x);
    }
    int q=0;
    for(int j=n;j<n+k;j++)if(!E.arr[j].empty())q++;
    cout<<E.r-q<<" "<<q<<'\n';
    for(int j=n;j<n+k;j++)if(!E.arr[j].empty()){
      for(int t=n;t<n+k;t++)
         cout<<(t<j||t>=E.end[j]?0:E.arr[j][t-j])<<" ";
      cout<<'\n';
    }
    cout.flush();
  }
}
"""
    cpp = here / f"fast{prime}.cpp"
    cpp.write_text(code)
    subprocess.run(
        [
            "c++",
            "-std=c++20",
            "-O3",
            f"-DPRIME={prime}",
            str(cpp),
            "-o",
            str(here / f"fast{prime}"),
        ],
        check=True,
    )


def worker(prime):
    exe = here / f"fast{prime}"
    if not exe.exists():
        compile_fast(prime)
    return subprocess.Popen(
        [str(exe)], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True
    )


def solve(p, n, k, A):
    p.stdin.write(f"{n} {k} {len(A)}\n")
    for row in sorted(A, key=lambda a: (max(a, default=-1), len(a))):
        p.stdin.write(
            str(len(row)) + " " + " ".join(f"{i} {a}" for i, a in row.items()) + "\n"
        )
    p.stdin.flush()
    a, b = map(int, p.stdout.readline().split())
    M = [list(map(int, p.stdout.readline().split())) for i in range(b)]
    return a, M


def build(prime):
    src = (here.parent / "compact.cpp").read_text().split("struct Wave")[0]
    src += r"""
int main(){
  ios::sync_with_stdio(false);cin.tie(nullptr);
  for(int i=1;i<P;i++)for(int j=1;j<P;j++)if(i*j%P==1)inv[i]=j;
  int n,m;
  while(cin>>n>>m){
    Elim E(n);
    for(int i=0;i<m;i++){
      int size;cin>>size;Row x(n,0);
      for(int z=0;z<size;z++){
        int j,c;cin>>j>>c;assert(j>=0&&j<n&&c>=0&&c<P);x[j]=c;
      }
      E.add(x);
    }
    cout<<n-E.r<<'\n';
    for(int y=0;y<n;y++) if(E.arr[y].empty()){
        Row x(n);x[y]=1;
        for(int i=y-1;i>=0;i--)if(!E.arr[i].empty()){
            long long k=0;
            for(int j=i+1;j<E.end[i];j++)k+=E.arr[i][j-i]*x[j];
            x[i]=md(-k%P);
        }
        for(int i=0;i<n;i++)cout<<x[i]<<" ";
        cout<<'\n';
    }
    cout.flush();
  }
}
"""
    cpp = here / f"ker{prime}.cpp"
    cpp.write_text(src)
    subprocess.run(
        [
            "c++",
            "-std=c++20",
            "-O3",
            f"-DPRIME={prime}",
            str(cpp),
            "-o",
            str(here / f"ker{prime}"),
        ],
        check=True,
    )


def ker(n, A, P):
    exe = here / f"ker{P}"
    if not exe.exists():
        build(P)
    with subprocess.Popen(
        [str(exe)], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True
    ) as p:
        p.stdin.write(f"{n} {len(A)}\n")
        for row in sorted(A, key=lambda a: (max(a, default=-1), len(a))):
            p.stdin.write(
                str(len(row))
                + " "
                + " ".join(f"{i} {v}" for i, v in row.items())
                + "\n"
            )
        p.stdin.flush()
        m = int(p.stdout.readline())
        out = [list(map(int, p.stdout.readline().split())) for _ in range(m)]
        p.stdin.close()
    return out
