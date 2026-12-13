// Full polynomial evaluations for the two highest relative profiles.
#include <array>
#include <cassert>
#include <iostream>
#include <unordered_map>
#include <vector>
using namespace std;
using ll=long long;
const int p=104729;

int eps(int i,int j,int k,int l,int m){
 int h[]={i,j,k,l,m};int r=1;
 for(int a=0;a<5;a++)for(int b=0;b<a;b++){
  if(h[a]==h[b])return 0;
  if(h[a]<h[b])r=-r;
 }
 return r;
}
struct T{int i,j,k,v;};
struct Sample{
 vector<T> F,Y;
 Sample(){
   int i,j,k,x,h;
   cin>>h;assert(0<h&&h<=12);
   int t[5][5][5]={};
   for(int a=0;a<h;a++){
      cin>>i>>j>>k>>x;
      assert(0<=i&&i<5&&0<=j&&j<5&&0<=k&&k<5&&j!=k&&0<x&&x<=13);
      F.push_back({i,j,k,x});F.push_back({i,k,j,-x});
      t[i][j][k]+=x;t[i][k][j]-=x;
   }
   // Y is the differential of the second derivative of X.
   for(int i=0;i<5;i++)for(int j=0;j<5;j++)for(int k=0;k<5;k++){
      assert(t[i][j][k]+t[j][k][i]+t[k][i][j]==0);
      int z=0;
      for(auto&a:F)if(a.i==j&&a.j<a.k)for(auto&b:F)if(b.i==k&&b.j<b.k)
         z+=a.v*b.v*eps(i,a.j,a.k,b.j,b.k);
      if(z)Y.push_back({i,j,k,z});
   }
 }
};
using Row=array<int,3>;
using G=vector<Row>;
// Each epsilon has one five-bit mask. Register E is the upper index
// of Y, and E+1 is the fixed marked vector when a mark is present.
struct Eval{
 const G &g; const Sample &s;
 int E;
 int c[10]={};
 unordered_map<ll,int> cache[15];
 int rec(int idx){
    if(idx==int(g.size()))return 1;
    ll key=0;
    if(idx>=6&&idx<=12){
      for(int i=0;i<=E;i++)key=(key<<5)+c[i];
      auto it=cache[idx].find(key);
      if(it!=cache[idx].end())return it->second;
    }
    ll t=0;
    for(auto&a:s.F){
      int u=g[idx][0],v=g[idx][1],w=g[idx][2];
      // Swapping the last two form indices negates both factors
      // when they meet the same epsilon. Count the increasing order twice.
      if(v==w&&a.j>a.k)continue;
      int z=c[u],b=1<<a.i;
      if(u>=E?z!=b:(z&b))continue;
      int sign=u>=E?0:__builtin_parity(z>>a.i);
      c[u]=z|b;
      int y=c[v],d=1<<a.j;
      if(v>=E?y==d:!(y&d)){
        sign^=v>=E?0:__builtin_parity(y>>a.j);
        c[v]=y|d;
        int x=c[w],h=1<<a.k;
        if(w>=E?x==h:!(x&h)){
           sign^=w>=E?0:__builtin_parity(x>>a.k);
           c[w]=x|h;
           t+=(v==w?2:1)*(sign?-a.v:a.v)*rec(idx+1);
           c[w]=x;
        }
        c[v]=y;
      }
      c[u]=z;
    }
    if(key)cache[idx][key]=t%p;
    return t%p;
 }
 int val(){
   c[E+1]=1;
   ll t=0;
   for(auto&a:s.Y){
     c[E]=1<<a.i;
     int u=g[0][1],v=g[0][2];
     if((u>=E&&c[u]!=(1<<a.j))||(v>=E&&c[v]!=(1<<a.k)))continue;
     c[u]=1<<a.j;c[v]=1<<a.k;
     t+=a.v*rec(1);
     if(u<E)c[u]=0;
     if(v<E)c[v]=0;
   }
   return (p+t%p)%p;
 }
};
int main(){
 int E;cin>>E;assert(E==6||E==8);
 int m=E==6?21:20;
 vector<Sample> S(m);
 for(int i=0;i<m;i++){
    G g(E==6?11:14);
    for(auto&r:g)for(int&x:r){cin>>x;assert(0<=x&&x<=E+1);}
    for(auto&s:S)cout<<Eval{g,s,E}.val()<<" ";
    cout<<endl;
 }
}
