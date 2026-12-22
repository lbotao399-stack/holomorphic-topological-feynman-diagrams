// Fixed highest-vector tests for the two-row adjoint quotient.
#include <algorithm>
#include <array>
#include <cassert>

#include <cstdint>
#include <iostream>

#include <numeric>

#include <unordered_map>
#include <vector>
using namespace std;
constexpr int P = 1009, N = 43;
int mod(long long a) {
  int x = a % P;
  return x < 0 ? x + P : x;
}
int inv(int a) {
  int b = 1;
  for (int c = P - 2; c; c >>= 1, a = mod(a * a))
    if (c & 1)
      b = mod(a * b);
  return b;
}
using Vec = array<int, N>;
using W = uint32_t;
using Block = array<W, 6>;
using Pairing = array<uint64_t, 7>;

uint64_t mix(uint64_t x) {
  x += 0x9e3779b97f4a7c15ULL;
  x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
  x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
  return x ^ (x >> 31);
}
struct Hash {
  template <class X, size_t n> size_t operator()(const array<X, n> &a) const {
    uint64_t u = 11;
    for (auto y : a)
      u = u * 0x9e3779b97f4a7c15ULL + y;
    return mix(u);
  }
};
int nrows;

int len(uint64_t x) { return (67 - __builtin_clzll(x)) / 4; }
uint64_t cyclic(uint64_t x, int n) {
  uint64_t y = x;
  for (int i = 1; i < n; ++i) {
    x = (x >> 4) + ((x & 15) << (4 * (n - 1)));
    y = min(y, x);
  }
  return y;
}
vector<pair<uint64_t, int>> expand(uint32_t w) {
  if (w < 16)
    return {{w, 1}};
  int n = len(w);
  vector<pair<uint64_t, int>> out;
  for (auto [x, z] : expand(w >> 4)) {
    out.push_back({(x << 4) + (w & 15), z});
    out.push_back({x + (uint64_t(w & 15) << (4 * (n - 1))), -z});
  }
  return out;
}
using Trace = array<Vec, 6>;
unordered_map<Block, Trace, Hash> tc;
unordered_map<Block, Vec, Hash> splitc;
// Apply fixed linear functionals to symmetrized products in cyclic words.
const Trace &value(Block b) {
  sort(b.begin(), b.end());
  auto [it, newdata] = tc.try_emplace(b);
  if (!newdata)
    return it->second;
  Trace &t = it->second;
  t = {};
  int q = 0, n = 0;
  for (W w : b)
    if (w) {
      ++q;
      n += len(w);
    }
  vector<W> tail;
  for(auto w:b)if(w)tail.push_back(w);
  auto head=tail.back();tail.pop_back();
  auto hword=expand(head);
  unordered_map<uint32_t,vector<pair<uint64_t,int>>> tbl;
  for(auto w:tail)if(!tbl.count(w))tbl[w]=expand(w);
  vector<pair<uint64_t,int>> e;
  int copies=1;
  for(int i=0;i<tail.size();++i){
    int mult=1;while(i>=mult&&tail[i]==tail[i-mult])++mult;
    copies*=mult;
  }
  do {
    e=hword;
    for(auto w:tail){
      auto &next=tbl[w];
      int l=len(w);
      if(l==1){
        for(auto &zz:e)zz.first=(zz.first<<4)|w;
      }else{
        auto hold=e;e.clear();
        for(auto [x,z]:hold)
          for(auto [y,k]:next)e.push_back({(x<<(l*4))|y,z*k});
      }
    }
    for (auto [x, sgn] : e) {
      uint64_t h = cyclic(x, n);
      for (int i = 0; i < nrows; ++i) {
        if (q == 6)
          for (int j = 0; j < 2; ++j)
            t[j][i] += sgn * (int)(mix(h + ((17 * i + j + 1ULL) << 40)) % P);
        else
          for (int j = 2; j < 6; ++j)
            if ((q == 2) == (j == 3))
              t[j][i] += sgn * (int)(mix(h + ((17 * i + j + 1ULL) << 40)) % P);
      }
    }
  } while (next_permutation(tail.begin(), tail.end()));
  for (auto &v : t)
    for (int &i : v)
      i = mod(i*copies);
  return t;
}
bool test851=false;
const Vec &split(Block b) {
  sort(b.begin(), b.end());
  auto [it, first] = splitc.try_emplace(b);
  if (!first)
    return it->second;
  auto &v = it->second;
  v = {};
  for (int i = 0; i < 6; ++i)
    for (int j = 0; j < i; ++j) {
      Block a{}, c{};
      int k = 0, l = 0;
      for (int z = 0; z < 6; ++z)
        if (z == i || z == j)
          a[k++] = b[z];
        else
          c[l++] = b[z];
      if(test851&&len(a[0])+len(a[1])!=4)continue;
      auto &e = value(a)[3];
      auto &f = value(c)[2];
      for (int z = 0; z < nrows; ++z)
        v[z] = mod(v[z] + e[z] * f[z]);
    }
  return v;
}
// Alternate labels in each column of a highest shape. A word uses four
// bits per letter, with the leftmost letter in the least significant digit.
int digit(char c) { return c >= 'a' ? 10 + c - 'a' : c - '0'; }
bool action=false,triple_on=false;

struct Plan {
  array<int, 12> sizes;
  vector<int> slots;
};
using FS = unordered_map<Pairing, int, Hash>;
struct Shape {
  vector<int> heights, base, lab;
  int n;
  string name;
  Shape(string s) : name(s) {
    for (int j = 0; j < digit(s[0]); ++j) {
      base.push_back(lab.size());
      int r = 0;
      for (char a : s)
        if (digit(a) > j)
          lab.push_back(++r);
      heights.push_back(r);
    }
    n = lab.size();
  }
  void calculate(const Plan &a, int s, FS &f) const {
    Pairing y{};
    int start = action ? 1 : 0;
    if (action)
      y[6] = lab[a.slots[0]];
    for (int k = 0; k < 6; ++k) {
      W w[2] = {};
      for (int j = 0; j < 2; ++j) {
        int d = a.sizes[k * 2 + j];
        for (int r = 0; r < d; ++r)
          w[j] |= lab[a.slots[start + r]] << (4 * r);
        if (d > 1) {
          int x = (w[j] >> (4 * (d - 2))) & 15, z = w[j] >> (4 * (d - 1));
          if (x == z)
            return;
          if (x > z) {
            s = -s;
            w[j] ^= ((x ^ z) * 17) << (4 * (d - 2));
          }
        }
        start += d;
      }
      if (w[0] == w[1])
        return;
      if (w[0] > w[1]) {
        swap(w[0], w[1]);
        s = -s;
      }
      y[k] = w[0] + (uint64_t(w[1]) << 20);
    }
    sort(y.begin(), y.begin() + 6);
    f[y] += s;
  }
  void walk(const Plan &a, int i, int sign, FS &f) {
    if (i == (int)heights.size() || heights[i] == 1) {
      calculate(a, sign, f);
      return;
    }
    int b = base[i], h = heights[i];
    auto rec = [&](auto &&self, int j, int s) -> void {
      if (j == h - 1) {
        walk(a, i + 1, s, f);
        return;
      }
      for (int r = j; r < h; ++r) {
        swap(lab[b + j], lab[b + r]);
        self(self, j + 1, j == r ? s : -s);
        swap(lab[b + j], lab[b + r]);
      }
    };
    rec(rec, 0, sign);
  }
};
struct Eval {
  array<Vec, 3> out;
};
struct Duo {
  size_t operator()(const array<Block, 2> &x) const {
    return mix(Hash{}(x[0])) ^ Hash {}(x[1]);
  }
};
Eval evaluate(Shape &shape, const FS &f, bool second) {
  unordered_map<array<Block, 2>, int, Duo> terms;
  for (auto &[y, c] : f)
    if (c) {
      for (int k = 0; k < 32; ++k) {
        array<Block, 2> b{};
        for (int i = 0; i < 6; ++i) {
          auto s = (k >> i) & 1;
          b[s][i] = y[i] & 1048575;
          b[s ^ 1][i] = y[i] >> 20;
        }
        sort(b[0].begin(), b[0].end());
        sort(b[1].begin(), b[1].end());
        if (b[1] < b[0])
          swap(b[1], b[0]);
        terms[b] += __builtin_parity(k) ? -c : c;
      }
    }
  Eval e{};
  for (auto &[b, c] : terms)
    if (c) {

      auto &x = value(b[0]);
      auto &y = value(b[1]);
      for (int i = 0; i < nrows; ++i)
        e.out[0][i] = mod(e.out[0][i] +
                          1LL * c * (x[0][i] * y[1][i] + y[0][i] * x[1][i]));
      if (second) {
        auto &v = split(b[0]);
        auto &w = split(b[1]);
        for (int i = 0; i < nrows; ++i)
          e.out[1][i] =
              mod(e.out[1][i] + 1LL * c * (x[0][i] * w[i] + y[0][i] * v[i]));
      }
    }
  if (triple_on){
    for(auto &[b,c]:terms)if(c){
      struct Row{W p,q; int v,w;};
      Row rows[2][15];
      for(int side=0;side<2;++side){
        int z=0;
        for(int i=0;i<6;++i)for(int j=0;j<i;++j){
          Block left{};
          int r=0;
          for(int k=0;k<6;++k)if(k!=i&&k!=j)left[r++]=b[side][k];
          auto &u=value(left)[2];
          rows[side][z++]={b[side][i],b[side][j],u[0],u[1]};
        }
      }
      long long x=0,y=0;
      for(auto &a:rows[0])for(auto &h:rows[1]){
        auto &u=value({a.p,a.q,h.p,h.q,0,0})[4];
        x+=1LL*a.v*h.v*u[0];
        y+=1LL*a.w*h.w*u[1];
      }
      e.out[2][0]=mod(e.out[2][0]+1LL*c*mod(x));
      e.out[2][1]=mod(e.out[2][1]+1LL*c*mod(y));
    }
  }
  return e;
}
struct Rank{
  vector<vector<int>> piv;
  int rank=0;
  Rank(int n):piv(n){}
  bool add(vector<int> x){
    int n=piv.size();
    for(int i=0;i<n;++i)if(x[i]){
       if(piv[i].empty()){
         int k=inv(x[i]);
         for(int j=i;j<n;++j)x[j]=mod(k*x[j]);
         piv[i]=x; ++rank;return true;
       }
       int k=x[i];
       for(int j=i;j<n;++j)x[j]=mod(x[j]-k*piv[i][j]);
    }
    return false;
  }
};
int main(){
  {
    test851=true;nrows=1; Shape sh("851");string col="111131111111/513a92b8d407c6";
    Plan p{}; for(int k=0;k<12;k++)p.sizes[k]=digit(col[k]);
    for(int k=13;k<27;k++)p.slots.push_back(digit(col[k]));
    FS f;sh.walk(p,0,1,f);auto e=evaluate(sh,f,true);
    assert(e.out[0][0]==0&&e.out[1][0]==125);
    cout<<"851 at 14 with metric length four "<<e.out[1][0]<<endl;
    test851=false;
  }
  int mode,need;
  string name;
  while(cin>>name>>mode>>need){
    tc.clear();splitc.clear();
    Shape sh(name);
    nrows=need+3;
    assert(sh.n==16&&nrows<=N&&(mode==2||mode==3));
    triple_on=mode==3;
    Rank rr(nrows*mode);
    for(int k=0;k<need;++k){
      string col;cin>>col;
      assert(col.size()==29&&col[12]=='/');
      Plan p{};int n=0;
      for(int i=0;i<12;++i){
        p.sizes[i]=digit(col[i]);
        assert(1<=p.sizes[i]&&p.sizes[i]<=5);
        n+=p.sizes[i];
      }
      assert(n==16);
      for(int j=13;j<29;++j)p.slots.push_back(digit(col[j]));
      auto check=p.slots;sort(check.begin(),check.end());
      for(int j=0;j<16;++j)assert(check[j]==j);
      FS f;sh.walk(p,0,1,f);
      auto e=evaluate(sh,f,true);
      vector<int> x;
      for(int j=0;j<mode;++j)for(int i=0;i<nrows;++i)x.push_back(e.out[j][i]);
      assert(rr.add(x));
      if(tc.size()>50000){tc.clear();splitc.clear();}
    }
    cout<<name<<" "<<rr.rank<<endl;
  }
}
