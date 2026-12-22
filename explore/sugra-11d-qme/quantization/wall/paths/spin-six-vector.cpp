// Relative five-vector differential. In the sixth Taylor momentum take t^2.
// The first five momenta and all polarizations have integral representatives.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdlib>
#include <iostream>
#include <random>
#include <set>
#include <vector>
using namespace std;

constexpr int p=1009;
int inv[1010];
int mod(int a) { return (a % p + p) % p; }
using Vec = array<int, 5>;
using Frame = array<Vec, 5>;
using Table = vector<int>;
struct SignPerm {
  Vec perm;
  int sign;
};
vector<SignPerm> perms;
vector<Vec> graphs;
vector<Table> tabs;
void setup() {
  Vec s{0, 1, 2, 3, 4};
  do {
    int sign = 1;
    for (int i = 0; i < 5; ++i)
      for (int j = 0; j < i; ++j)
        if (s[j] > s[i])
          sign = -sign;
    perms.push_back({s, sign});
  } while (next_permutation(s.begin(), s.end()));
  set<Vec> seen;
  for (int i = 0; i < 1024; ++i) {
    Vec f;
    for (int j = 0; j < 5; ++j) {
      f[j] = (i >> (2 * j)) & 3;
      f[j] += f[j] >= j;
    }
    if (seen.count(f))
      continue;
    graphs.push_back(f);
    for (auto &b : perms) {
      Vec h;
      for (int j = 0; j < 5; ++j)
        h[b.perm[j]] = b.perm[f[j]];
      seen.insert(h);
    }
  }
  assert(graphs.size()==13 && seen.size()==1024);
}
void tableaux(vector<int> heights, Table t) {
  if (t.size()==heights.size()) {tabs.push_back(t); return;}
  for (int mask=1;mask<32;++mask) {
    if (__builtin_popcount(mask)!=heights[t.size()]) continue;
    int sum=0;
    for(int i=0;i<5;++i){
      if (!t.empty()) sum+=((t.back()>>i)&1)-((mask>>i)&1);
      if(sum<0) break;
    }
    if(sum<0)continue;
    t.push_back(mask);
    tableaux(heights,t);
    t.pop_back();
  }
}
int det(const Frame &f) {
  int s = 0;
  for (auto &b : perms) {
    int v = b.sign;
    for (int i = 0; i < 5; ++i)
      v = v * f[i][b.perm[i]] % p;
    s += v;
  }
  return mod(s);
}
int minor(const Frame& f, int mask) {
  if(!mask)return 1;
  int sign=1,value=0;
  int i=__builtin_popcount(mask)-1;
  for(int j=4;j>=0;--j)if(mask>>j&1) {
    value+=sign*f[j][i]*minor(f,mask^(1<<j));
    sign=-sign;
  }
  return mod(value);
}
struct Poly {
  int a, b, c;
  Poly operator*(const Poly &q) const {
    return {a * q.a % p, (a * q.b + b * q.a) % p,
            (a * q.c + b * q.b + c * q.a) % p};
  }
  int coeff(const Poly &q) const { return (a * q.c + b * q.b + c * q.a) % p; }
};
const Poly one{1, 0, 0};
struct Elim {
  int rank = 0;
  vector<vector<int>> piv;
  vector<int> row;
  Elim(int n) : piv(n), row(n) {}
  void reduce() {
    for (int &x : row)
      x = mod(x);
    int d = row.size();
    for (int i = 0; i < d; ++i) {
      if (!row[i])
        continue;
      if (piv[i].empty()) {
        int a = inv[row[i]];
        for (int j = i; j < d; ++j)
          row[j] = row[j] * a % p;
        piv[i] = row;
        rank++;
        break;
      }
      int a = p - row[i];
      for (int j = i; j < d; ++j)
        row[j] = (row[j] + a * piv[i][j]) % p;
    }
    fill(row.begin(), row.end(), 0);
  }
};
mt19937 rng(572);
using SignedMinor = pair<int,int>;
vector<vector<vector<SignedMinor>>> mapped;
void prepare() {
  mapped.clear();
  for (auto &b:perms) {
    vector<vector<SignedMinor>> tab;
    for(auto &t:tabs) {
      vector<SignedMinor> v;
      for (int m:t){
        int a=0,sgn=1;
        for(int i=0;i<5;++i)if(m>>i&1){
          int j=b.perm[i];
          if(__builtin_popcount(a>>j)%2)sgn=-sgn;
          a|=(1<<j);
        }
        v.emplace_back(a,sgn);
      }
      tab.push_back(v);
    }
    mapped.push_back(tab);
  }
}
void sample(Elim &E,int power) {
  array<Vec, 6> P, X;
  int M[6][6]{};
  Frame F;
  for (int i = 0; i < 6; ++i) {
    int v = 0;
    P[i][0] = rng() % p;
    for (int j = 1; j < 5; ++j) {
      P[i][j] = rng() % p;
      int u = rng() % p;
      X[i][j] = u * P[i][0] % p;
      v -= u * P[i][j];
    }
    X[i][0] = mod(v);
    if (i < 5)
      F[i] = P[i];
  }
  for (int i = 0; i < 6; ++i) {
    for (int j = 0; j < 6; ++j)
      for (int k = 0; k < 5; ++k)
        M[i][j] = (M[i][j] + X[i][k] * P[j][k]) % p;
    assert(!M[i][i]);
  }
  int v = det(F);
  for (int k = 0; k < 5; ++k) {
    // Replace k by [5,k]. Restoring position k cancels its CE sign.
    F[k] = P[5];
    Poly d{v, det(F), 0};
    F[k] = P[k];
    Poly dd=one; for(int i=0;i<power;++i)dd=dd*d;
    Poly contraction[5][5], minors[32];
    for (int i = 0; i < 5; ++i)
      for (int j = 0; j < 5; ++j) {
        if (i == j)
          contraction[i][j] = {0, 0, 0};
        else if (i == k)
          contraction[i][j] = {M[5][k] * M[k][j] % p, -M[k][5] * M[5][j] % p, 0};
        else
          contraction[i][j] = {M[i][j], j == k ? M[i][5] : 0, 0};
      }
    for(int m=1;m<31;++m){
      int a=minor(F,m),b=0;
      if(m>>k&1){F[k]=P[5]; b=minor(F,m);F[k]=P[k];}
      minors[m]={a,b,0};
    }
    vector<Poly> extra(tabs.size());
    for(int b=0;b<int(perms.size());++b) {
      auto &s=perms[b].perm;
      for(int i=0;i<int(tabs.size());++i){
        Poly z=one;
        int sign=(power%2)?1:perms[b].sign;
        for(auto [m,q]:mapped[b][i]){z=z*minors[m];sign*=q;}
        extra[i]={sign*z.a,sign*z.b,sign*z.c};
      }
      for(int j=0;j<13;++j){
        Poly g=dd;
        for(int i=0;i<5;++i)g=g*contraction[s[i]][s[graphs[j][i]]];
        int offset=j*tabs.size();
        for(int i=0;i<int(tabs.size());++i) E.row[offset+i]+=g.coeff(extra[i]);
      }
    }
  }
  E.reduce();
}
int main(){
  for(int i=1;i<p;++i)for(int j=1;j<p;++j)if(i*j%p==1)inv[i]=j;
  setup();
  Vec v;
  int dim;
  while(cin>>v[0]>>v[1]>>v[2]>>v[3]>>v[4]>>dim){
    assert(v[4]>=3);
    vector<int> heights;
    for(int i=v[4];i<v[0];++i)heights.push_back(count_if(v.begin(),v.end(),[&](int j){return j>i;}));
    tabs.clear();
    tableaux(heights,{});
    prepare();
    Elim E(13*tabs.size());
    for(int i=0;i<dim+12&&E.rank<dim;++i)sample(E,v[4]);
    for(int i:v)cout<<i<<" ";
    cout<<dim<<" "<<E.row.size()<<" "<<E.rank<<endl;
  }
}
