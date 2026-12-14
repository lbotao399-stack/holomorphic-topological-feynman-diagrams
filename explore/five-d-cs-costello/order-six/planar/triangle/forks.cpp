// Union over the two free rows, with only three fixed pendant residuals.
#include <numeric>
#include "fork-checks.hpp"
long long sweep(int r, int n, vector<int>&squares, bool same) {
  int pivots = same ? 2 : 3;
  const int cnt = 360;
  vector<P> mats(cnt);
  for (auto &m : mats)
    for (int &i : m)
      cin >> i;
  struct FT {
    int sign;
    vector<array<int, 3>> tri;
  };

  vector<Cand> C[cnt][3];
  long long retained = 0;

  int m;
  while (cin >> m && m) {
    int T[13][3];
    for (auto &v : T)
      for (int &j : v)
        cin >> j;
    vector<P> match(m);
    vector<int> roots(m);
    vector<vector<vector<FT>>> W(m);
    for (int j = 0; j < m; j++) {
      for (auto &z : match[j])
        cin >> z;
      cin >> roots[j];
      int n;
      cin >> n;
      W[j].resize(n);
      for (auto &u : W[j]) {
        cin >> n;
        u.resize(n);
        for (auto &z : u) {
          cin >> z.sign >> n;
          z.tri.resize(n);
          for (auto &r : z.tri)
            for (int &t : r)
              cin >> t;
        }
      }
    }
    int p[9] = {0, 7, 8, 1, 2, 3, 4, 5, 6};
    do {
      bool ok = true;
      for (auto &v : T)
        for (int r = 0; r < 3; r++)
          if (p[v[r]] == 8 && p[v[(r + 1) % 3]] > p[v[(r + 2) % 3]])
            ok = false;
      if (!ok)
        continue;
      V f;
      f.set();
      for (auto &v : T)
        f &= s[p[v[0]]][p[v[1]]][p[v[2]]];
      if (f.none())
        continue;
      for (int j = 0; j < m;) {
        P t = match[j];
        for (int &a : t)
          a = p[a + 3];

        int pivot = roots[j];
        if (same) {
          if (t[3] > t[4]) swap(t[3],t[4]);
        } else if (t[0]>t[2]) {
          swap(t[0],t[2]);
          swap(t[3],t[5]);
          pivot=2-pivot;
        }
        int k = int(find(mats.begin(), mats.end(), t) - mats.begin());
        assert(k < cnt);
        if (k % n != r) {
          do {
            j++;
          } while (j < m && match[j] == match[j - 1] && roots[j]==roots[j-1]);
          continue;
        }

        // Union over tight choices at both nonpivot centers.
        V good;
        do {
          V h = f;
          for (auto &q : W[j]) {
            V ok;
            for (auto &z : q) {
              V pass;
              for (auto &r : z.tri)
                pass ^= s[p[r[0]]][p[r[1]]][p[r[2]]];
              if (z.sign == ((z.tri.size() & 1) ? -1 : 1))
                pass.flip();
              ok |= pass;
            }
            h &= ok;
            if (h.none())
              break;
          }
          good |= h;
          retained++;
          j++;
        } while (j < m && match[j] == match[j - 1] && roots[j]==roots[j-1]);
        if (good._Find_first() >= N)
          continue;
        int adj[9] = {};
        for (auto &tri : T)
          for (int r = 0; r < 3; r++) {
            int i = p[tri[r]], j = p[tri[(r + 1) % 3]];
            adj[i] |= 1 << j;
            adj[j] |= 1 << i;
          }

        U mask = U(511)<<27;
        for(int i=0;i<3;i++) {
          int x=adj[t[3+i]]^(1<<t[(same&&i==1)?0:i]);
          assert(__builtin_popcount(x)>=3);
          mask |= U(x)<<(9*i);
        }
        C[k][pivot].push_back({mask,0,{}});
        auto&Z=C[k][pivot].back().keys;
        Z.reserve(good.count());
        for (int u = good._Find_first(); u < N; u = good._Find_next(u))
          Z.push_back(u);
      }
    } while (next_permutation(p + 3, p + 9));
  }
  vector<int> vals(N);
  vector<vector<U>> tmp(N);

  for(int l=r;l<cnt;l+=n){
    for(int b=0;b<pivots;b++){
      auto& candidates = C[l][b];
      for(auto& X:candidates) for(int u:X.keys) tmp[u].push_back(X.m);
      vector<Cand>().swap(candidates);
      for(int u=0;u<N;u++){
        int v=pack(tmp[u],u);
        vals[u]=b?min(vals[u],v):v;
        tmp[u].clear();
      }
    }
    for(int u=0;u<N;u++) squares[u]+=vals[u]*vals[u];
  }
  assert(cin&&m==0);
  return retained;
}
int main() {
  init();
  vector<int> A(N), B(N);
  for (bool same : {true, false}) {
    auto &squares = same ? A : B;
    int runs=4;
    auto pos=cin.tellg();
    long long retained=0;
    for(int r=0;r<runs;r++){
      cin.seekg(pos);
      retained+=sweep(r,runs,squares,same);
    }
    cout << retained << " " << *max_element(squares.begin(),squares.end()) << " ";
  }
  long long gap=-1000000000000LL;
  for(int i=0;i<N;i++){
    long long value=3LL*A[i]+2LL*B[i];
    gap=max(gap,loss[i]+6000LL*value);
  }
  cout << N << " " << gap << endl;
}
