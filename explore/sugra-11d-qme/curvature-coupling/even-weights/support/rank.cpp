// Exact sparse evaluations of the horizontal differential on top sheaf cohomology.
// Input is the nonempty profile list from check.py, one profile per line.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdlib>
#include <iostream>
#include <map>
#include <random>
#include <utility>
#include <vector>
using namespace std;
using ll=long long;
using V=vector<int>;
const int P=104729;
mt19937 rng(1);
int fac[]={1,1,2,6,24,120,720,5040};
int sgn(int n){return n&1?-1:1;}
// Slot zero codes either a vector index or a strictly ordered pair of form
// indices. The other five slots are a polynomial monomial's powers.
struct Pt{
  int v[6]={};
  bool operator<(const Pt& o)const{return lexicographical_compare(v,v+6,o.v,o.v+6);}
};
struct Jet{
  int t; // t=2(F1),3(X2)..; F0=0
  map<Pt,int> c;
  void add(int i,int j,V p,int z){
    if(i==j)return;
    if(j>=0&&i>j)swap(i,j),z=-z;
    Pt w; w.v[0]=i+5*(j+1);for(int a:p)w.v[a+1]++;
    c[w]+=z;
  }
};
struct Entry{int z,a[6];};
using EE=vector<Entry>;
// Restore all indexed jet entries, including derivative factorials.
EE expand(const Jet& h){
  EE r;
  for(auto [p,z]:h.c)if(z){
    int i=p.v[0]%5,j=p.v[0]/5-1;
    V w;
    for(int a=0;a<5;a++){
      w.insert(w.end(),p.v[a+1],a);z*=fac[p.v[a+1]];
    }
    do{
      Entry e{z,{i,j}};
      copy(w.begin(),w.end(),e.a+1+(j>=0));
      r.push_back(e);
      if(j>=0){e.z*=-1;swap(e.a[0],e.a[1]);r.push_back(e);}
    }while(next_permutation(w.begin(),w.end()));
  }
  return r;
}
int eps5(int i,int j,int k,int l,int m){
  int p[]={i,j,k,l,m};int z=1;
  for(int a=0;a<5;a++)for(int b=0;b<a;b++){
    if(p[a]==p[b])return 0;
    if(p[a]<p[b])z*=-1;
  }return z;
}
// Inputs in vector-before-form order. Terms with no possible invariant
// source profile can be omitted. These brackets precede CE signs.
Jet bracket(const Jet& U,const Jet& V0){
  Jet W{U.t+V0.t-1};
  if(W.t<2||W.t>7)return W;
  for(auto [a,ca]:U.c)for(auto [b,cb]:V0.c)if(ca&&cb){
    int i=a.v[0]%5,j=a.v[0]/5-1,k=b.v[0]%5,l=b.v[0]/5-1;
    V w;for(int h=0;h<5;h++)w.insert(w.end(),a.v[h+1]+b.v[h+1],h);
    int z=ca*cb;
    auto op=[&](int n,int r,int s,int q){
      if(!q)return;
      V v=w;
      v.erase(find(v.begin(),v.end(),n));
      W.add(r,s,v,q*z);
    };
    if(j>=0&&l>=0){
      for(int m=0;m<5;m++)if(int p=eps5(m,i,j,k,l))W.add(m,-1,w,z*p);
    }else if(j<0&&l<0){
      op(i,k,-1,b.v[i+1]);
      op(k,i,-1,-a.v[k+1]);
    }else{
      assert(j<0);
      op(i,k,l,b.v[i+1]);
      for(int n=0;n<5;n++){
        if(i==k)op(n,n,l,a.v[n+1]);
        if(i==l)op(n,k,n,a.v[n+1]);
      }
    }
  }
  return W;
}

struct Profile{
  int q,b,r,x=0,h; V t;
  int id=0;
  void init(){
    for(int u:t)x+=u%2;
    h=(7+q-x)/2;
  }
};
using Jets=vector<Jet>;
// Sparse opposite-weight test jets. Trace subtraction on vector inputs
// and exterior differentiation of monomial potentials impose all constraints.
Jets sample(const Profile& p){
  while(true){
    Jets W;
    V support;
    for(int i=0;i<5;i++)support.insert(support.end(),p.h+(i<2?p.b:0),i);
    V upper;
    for(int i=0;i<p.x;i++){
      int u=rng()%5;
      upper.push_back(u);support.push_back(u);
    }
    shuffle(support.begin(),support.end(),rng);
    int idx=0;bool bad=false;
    for(int t:p.t){
      Jet J{t};
      V w;
      for(int j=0;j<t/2+2-(t%2);j++){
        assert(!support.empty());
        w.push_back(support.back());support.pop_back();
      }
      if(t%2){
        int i=upper[idx++],s=count(w.begin(),w.end(),i);
        if(!s)J.add(i,-1,w,1);
        else{
          int m=(i+1+rng()%4)%5;
          J.add(i,-1,w,count(w.begin(),w.end(),m)+1);
          *find(w.begin(),w.end(),i)=m;
          J.add(m,-1,w,-s);
        }
      }else{
        int i=w.back();w.pop_back();
        for(int j=0;j<int(w.size());j++){
          V v=w; int a=w[j];v.erase(v.begin()+j);
          J.add(a,i,v,1);
        }
      }
      if(J.c.empty()){bad=true;break;}
      W.push_back(J);
    }
    if(!bad){assert(support.empty());return W;}
  }
}
// extra=-1: value at C=e12. Otherwise take one directional derivative
// in the indicated skew coordinate before evaluating.
struct Trial{
  vector<EE> w;
  int s,extra=-1, pid;
};
vector<Profile> profiles;
vector<Trial> rows(const Profile& p,const Jets& L,bool dual){
  vector<Trial> out;
  auto add=[&](Jets J,int s,int d){
    V W;
    for(auto&u:J)W.push_back(u.t);
    sort(W.begin(),W.end());
    int id=-1;
    for(auto&r:profiles)if(r.q==p.q-dual&&r.b==p.b+(d>=0)&&r.t.size()==W.size()){
      V U=r.t;sort(U.begin(),U.end());
      if(U==W){id=r.id;break;}
    }
    if(id<0)return;
    Trial T;
    T.s=s;T.extra=d;T.pid=id;
    for(auto&u:J)if(u.t&1)T.w.push_back(expand(u));
    for(auto&u:J)if(!(u.t&1))T.w.push_back(expand(u));
    for(auto&v:T.w)if(v.empty())return;
    // reorder to profile
    V a;
    for(auto&u:J)if(u.t&1)a.push_back(u.t);
    for(auto&u:J)if(!(u.t&1))a.push_back(u.t);
    for(int i=0;i<int(a.size());i++)if(a[i]!=profiles[id].t[i]){
      int j=find(a.begin()+i,a.end(),profiles[id].t[i])-a.begin();
      assert(j<int(a.size()));
      if(a[i]%2)T.s*=-1;
      swap(a[i],a[j]);swap(T.w[i],T.w[j]);
    }
    out.push_back(move(T));
  };
  if(!dual){add(L,1,-1);return out;}
  for(int i=0;i<int(L.size());i++){
    for(int j=i+1;j<int(L.size());j++){
      Jets G{bracket(L[i],L[j])};
      for(int k=0;k<int(L.size());k++)if(k!=i&&k!=j)G.push_back(L[k]);
      add(G,j<p.x?sgn(i+j):i<p.x?sgn(i+1):1,-1);
    }
    for(int k=0;k<5;k++)for(int l=k+1;l<5;l++){
      Jet F{0};F.add(k,l,{},1);
      Jets G{bracket(L[i],F)};
      for(int j=0;j<int(L.size());j++)if(i!=j)G.push_back(L[j]);
      add(G,i<p.x?sgn(i+1):1,k+5*l);
    }
  }
  return out;
}
// Each lower slot has label: epsilon 0..5, C pair rows 6,7, matched X upper 8..12.
struct Graph{int a[11][6]={};};
Graph graph(const Profile& p){
  while(true){
    Jets W=sample(p);
    Graph G;
    vector<pair<int,int>> lo[5];
    V u[5];
    for(int i=0;i<int(W.size());i++){
      EE e=expand(W[i]);auto w=e[rng()%e.size()];
      int t=W[i].t;
      if(t&1)u[w.a[0]].push_back(i);
      for(int j=t%2;j<t/2+2;j++)lo[w.a[j]].emplace_back(i,j);
      G.a[i][0]=8+i;
    }
    bool bad=false;
    int z=p.b?rng()%(p.b+1):0;
    for(int j=0;j<5;j++){
      auto &v=lo[j];
      shuffle(v.begin(),v.end(),rng);
      for(int k:u[j]){
        auto [x,y]=v.back();v.pop_back();
        if(x==k)bad=true;
        G.a[x][y]=8+k;
      }
      if(j<2)for(int k=0;k<p.b;k++){
        auto [x,y]=v.back();v.pop_back();
        G.a[x][y]=6+((k<z)^j);
      }
      assert(v.size()==p.h);
      for(int k=0;k<p.h;k++){
        auto [x,y]=v[k];G.a[x][y]=k;
      }
    }
    for(int i=0;i<int(W.size());i++){
      int t=W[i].t;
      for(int j=2-(t%2);j<t/2+2;j++)
        for(int k=2-(t%2);k<j;k++)
          if(G.a[i][j]==G.a[i][k]&&G.a[i][j]<6)bad=true;
      if(t%2==0&&G.a[i][0]==G.a[i][1]&&G.a[i][0]>=6)bad=true;
    }
    if(!bad)return G;
  }
}
// Simultaneous polarization. The first six registers are Levi-Civita
// bit masks, the next two are packed C row counts, and the rest store
// matched upper vector indices. Reset each changed register on return.
struct Eval{
 const Profile& p;
 Graph g;
 const Trial& L;
 int n,x;
 int v[14]={};
 ll dfs(int i,int used){
    if(i==n){
      int l=v[6],r=v[7]; // base 8^i
      if(L.extra<0)return (l%8==r/8%8 && l/8%8==r%8)?sgn(l/8%8)*fac[l%8]*fac[r%8]:0;
      auto h=[&](int m,int t){
        int e=l-(1<<(3*m)),f=r-(1<<(3*t));
        if(!(l>>(3*m)&7)||!(r>>(3*t)&7)||e>=64||f>=64||e%8!=f/8||e/8!=f%8)return 0;
        return (l>>(3*m)&7)*(r>>(3*t)&7)*sgn(e/8)*fac[e%8]*fac[e/8];
      };
      int a=L.extra%5,c=L.extra/5;
      return h(a,c)-h(c,a);
    }
    int t=p.t[i];
    ll r=0;
    for(int j=0;j<n;j++)if(!(used>>j&1)&&p.t[j]==t){
      int sig=i<x?sgn(j-__builtin_popcount(used&((1<<j)-1))):1;
      for(auto&e:L.w[j]){
        int z=e.z*sig,k=0,h[6];
        for(;k<t/2+2;k++){
          int j1=g.a[i][k],u=e.a[k],d=v[j1];
          h[k]=d;
          if(j1<6){
            if(d>>u&1)break;
            z*=sgn(__builtin_popcount(d>>u));
            v[j1]=d|(1<<u);
          }else if(j1<8){
            if(u>=2&&(L.extra<0||(L.extra/5!=u&&L.extra%5!=u)))break;
            v[j1]=d+(1<<(3*u));
          }else{
            if(d&&d!=u+1)break;
            v[j1]=u+1;
          }
        }
        if(k==t/2+2)r+=z*dfs(i+1,used|(1<<j));
        while(k){--k;v[g.a[i][k]]=h[k];}
      }
    }
    return r%P;
 }
 int eval(){return (dfs(0,0)*L.s)%P;}
};
int eval(const Profile& p,Graph g,const vector<Trial>& row){
  ll s=0;
  for(auto&L:row)if(L.pid==p.id)s+=Eval{p,g,L,int(p.t.size()),p.x}.eval();
  return (s%P+P)%P;
}
struct Table{
  vector<V> mat;
  int rk=0;
  Table(int n):mat(n){}
  int put(V a){
    for(int i=0;i<int(a.size());i++)if(a[i]){
      if(mat[i].empty()){
        ll h=1,b=a[i];int k=P-2;
        while(k){if(k&1)h=h*b%P;b=b*b%P;k/=2;}
        for(auto&z:a)z=z*h%P;
        mat[i]=move(a);rk++;return i;
      }
      ll h=P-a[i];
      for(int j=i;j<int(a.size());j++)a[j]=(a[j]+h*mat[i][j])%P;
    }return -1;
  }
};
struct Basis{
  vector<Graph> G;
  vector<Jets> points;
  vector<vector<Trial>> R;
  vector<V> LU;
  V piv;
  // Convert a vector of evaluations back to coefficients in the chosen basis.
  void solve(V& a,int shift)const{
    int n=G.size();
    for(int i=0;i<n;i++){
      ll z=a[shift+i];
      for(int j=0;j<i;j++)z=(z+(ll)(P-LU[i][j])*a[shift+j])%P;
      a[shift+i]=z*piv[i]%P;
    }
    for(int i=n-1;i>=0;i--){
      ll z=a[shift+i];
      for(int j=i+1;j<n;j++)z=(z+(ll)(P-LU[i][j])*a[shift+j])%P;
      a[shift+i]=z;
    }
  }
};
Basis basis(const Profile&p){
   // greedily choose independent row and column by Schur complement
   Basis B;
   V& piv=B.piv;
   vector<V>& M=B.LU;
   int attempts=0;
   while(int(B.G.size())<p.r){
      auto L=sample(p);
      auto row=rows(p,L,false);
      V vec;
      for(auto &g:B.G)vec.push_back(eval(p,g,row));
      for(int k=0;k<int(B.G.size());k++){
         ll h=P-vec[k];
         for(int j=k+1;j<int(B.G.size());j++)vec[j]=(vec[j]+h*M[k][j])%P;
      }
      for(int tr=0;tr<3;tr++){
         attempts++;
         Graph g=graph(p);
         V col;
         for(auto&t:B.R)col.push_back(eval(p,g,t));
         col.push_back(eval(p,g,row));
         for(int k=0;k<int(B.G.size());k++){
            ll z=col[k];
            for(int j=0;j<k;j++)z=(z+(ll)(P-M[k][j])*col[j])%P;
            col[k]=z*piv[k]%P;
         }
         ll h=col.back();
         for(int j=0;j<int(B.G.size());j++)h=(h+(ll)(P-vec[j])*col[j])%P;
         if(h){
            ll v=1;
            for(int k=P-2;k;k/=2,h=h*h%P)if(k&1)v=v*h%P;
            piv.push_back(v);
            for(int k=0;k<int(B.G.size());k++)M[k].push_back(col[k]);
            vec.push_back(1);
            M.push_back(vec);
            B.G.push_back(g);B.R.push_back(row);B.points.push_back(L);break;
         }
         if(attempts>p.r*100+1000){cerr<<"FAIL "<<p.q<<" "<<p.b<<" "<<p.r<<" "<<B.G.size()<<endl;exit(2);}
      }
   }
   return B;
}

int main(){
  for(int i=2;i*i<=P;i++)assert(P%i);
  int q,b,r;
  while(cin>>q>>b>>r){
    Profile p{q,b,r};
    array<int,6> a;
    for(int&i:a)cin>>i;
    for(int t:{7,5,3,6,4,2})p.t.insert(p.t.end(),a[t-2],t);
    p.init();
    assert(p.h>=0&&p.h<=6&&p.b>=0&&p.b<=5&&p.t.size()<=10&&p.x<=5);
    p.id=profiles.size();
    profiles.push_back(p);
  }
  map<int,Basis> B;
  vector<V> previous;
  for(int q=5;q>=-7;q--){
    vector<vector<Trial>> R;
    for(auto&p:profiles)if(p.q==q){
      if(!B.count(p.id))B[p.id]=basis(p);
      for(auto&L:B[p.id].points)R.push_back(rows(p,L,true));
    }
    Table T(R.size());
    vector<V> current;
    for(auto&p:profiles)if(p.q==q-1){
      if(!B.count(p.id))B[p.id]=basis(p);
      for(auto&g:B[p.id].G){
        V a;
        for(auto&row:R)a.push_back(eval(p,g,row));
        T.put(a);
        // Additional check on signs and bases via two consecutive maps.
        int shift=0;
        for(auto&h:profiles)if(h.q==q){
          B[h.id].solve(a,shift);
          shift+=h.r;
        }
        if(q!=5){
          assert(previous.size()==a.size());
          V z(previous.at(0).size());
          for(int i=0;i<int(a.size());i++)if(a[i])
            for(int j=0;j<int(z.size());j++)z[j]=(z[j]+(ll)a[i]*previous[i][j])%P;
          for(int t:z)assert(!t);
        }
        current.push_back(move(a));
      }
    }
    previous=move(current);
    cout<<q<<" "<<T.rk<<endl;
  }
}
