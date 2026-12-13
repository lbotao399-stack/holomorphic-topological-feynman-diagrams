// Seven-slot invariant orbit evaluations on the eight-wave vector differential.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <cstdlib>
#include <numeric>
#include <random>
#include <set>
#include <vector>
using namespace std;
constexpr int P=11;
int small(int i){int t=i%P;return t>5?t-P:t<-5?t+P:t;}
int inv(int i){for(int t=1;t<P;t++)if(small(t*i)==1)return small(t);assert(false);return 0;}
using V=array<int,5>;
struct Wave{V p,u;};
V add(const V&a,const V&b,int x=1,int y=1){
 V v;for(int i=0;i<5;i++)v[i]=small(a[i]*x+b[i]*y);
 return v;
}
int dot(const V&a,const V&b){return small(inner_product(a.begin(),a.end(),b.begin(),0));}
int det(array<V,5> a){
 int z=1;
 for(int i=0;i<5;i++){
  int k=i;
  while(k<5&&!a[k][i])k++;
  if(k==5)return 0;
  if(k!=i){swap(a[i],a[k]);z=-z;}
  z=small(z*a[i][i]);
  if(i==4)break;
  int r=inv(a[i][i]);
  for(int j=i+1;j<5;j++)if(a[j][i]){
    int b=a[j][i]*r;
    for(int m=i+1;m<5;m++)a[j][m]=small(a[j][m]-a[i][m]*b);
  }
 }
 return z;
}
using W=array<Wave,8>;
mt19937 rng(20261213);
int sample(int n){return rng()%n;}
// The last slot is a form, so the conservation step is independent
// of all vector transversality constraints.
W inputs(int m,int x){
 W a{};
 for(int i=0;i<m-1;i++){
  if(i<5)a[i].p[i]=1;
  else for(int&y:a[i].p)y=small(sample(P));
  a[m-1].p=add(a[m-1].p,a[i].p,1,-1);
 }
 for(int i=0;i<m;i++){
  auto& t=a[i];
  if(t.p==V{})return inputs(m,x);
  for(int&y:t.u)y=small(sample(P));
  if(i<x){
   int j=0;while(!t.p[j])j++;
   t.u[j]=small(t.u[j]-dot(t.p,t.u)*inv(t.p[j]));
   assert(!dot(t.p,t.u));
  }
 }
 return a;
}
struct Test{W a;int sign;};
// Insert a bracket at the front of its type, vector slots first.
vector<Test> boundary(int x){
 vector<Test> out;
 auto a=inputs(8,x+1);
 for(int i=0;i<=x;i++)
 for(int j=i+1;j<8;j++){
  auto [p,u]=a[i];auto [q,v]=a[j];
  int h=dot(q,u);
  Wave fused{add(p,q),j<=x?add(v,u,h,-dot(p,v)):add(v,p,h,dot(v,u))};
  W b{};
  int k=0;
  if(j<=x)b[k++]=fused;
  for(int r=0;r<=x;r++)if(r!=i&&r!=j)b[k++]=a[r];
  assert(k==x);
  if(j>x)b[k++]=fused;
  for(int r=x+1;r<8;r++)if(r!=j)b[k++]=a[r];
  assert(k==7);
  out.push_back({b,((i+(j<=x?j:1))%2)?-1:1});
 }
 return out;
}
int bits(int n){return __builtin_popcount(n);}
int parity(int n){return __builtin_parity(n);}
using Map=array<int,7>;
int permute(int m,Map const&s,int&sign){
 int u=0;
 for(int i=0;i<7;i++)if((m>>i)&1){
  if(parity(u>>s[i]))sign=-sign;
  u|=1<<s[i];
 }
 return u;
}
constexpr int BATCH=192;
constexpr int MAX=192;
struct alignas(64) Values{int16_t v[BATCH];};
struct Atom{int p,a,i,j;};
// A determinant is coded by two masks, momenta then polarizations.
int lookup[128][128],pairing[7][7];
vector<Atom> atoms;
void atom_table(int x){
 for(int a=0;a<128;a++)if((a&((1<<x)-1))==0&&bits(a)<=2)
 for(int m=0;m<128;m++)if((a&m)==a&&bits(m)+bits(a)==5){
    lookup[m][a]=atoms.size();atoms.push_back({m,a,-1,-1});
 }
 for(int i=0;i<x;i++)for(int j=0;j<7;j++)if(i!=j){
  pairing[i][j]=atoms.size();atoms.push_back({0,0,i,j});
 }
 assert(atoms.size()<=MAX);
}
void weights(Test const&test,Values*vals,int k){
 int b=0;
 for(auto a:atoms){
  int y;
  if(a.i>=0)y=dot(test.a[a.i].u,test.a[a.j].p);
  else{
   array<V,5> sub{};int t=0;
   for(int i=0;i<7;i++)if((a.p>>i)&1)sub[t++]=test.a[i].p;
   for(int i=0;i<7;i++)if((a.a>>i)&1)sub[t++]=test.a[i].u;
   y=det(sub);
  }
  vals[b].v[k]=y;vals[b+atoms.size()].v[k]=-y;b++;
 }
}
// Every form polarization occurs in the same determinant as its
// momentum. At least two momentum derivatives land on each vector.
template<int X> struct Trial{
 static constexpr int K=(12-X)/2;
 Map f{};
 array<int,K> p{},a{};
 bool choose(){
  f={};p={};a={};
  for(int i=X;i<7;i++){
   int j=sample(K);
   if(bits(a[j])==2)return false;
   a[j]|=1<<i;p[j]=a[j];
  }
  int used[7]={};
  for(int j=0;j<K;j++){
   while(bits(p[j])+bits(a[j])<5)p[j]|=1<<sample(7);
   for(int h=0;h<7;h++)used[h]+=(p[j]>>h)&1;
  }
  for(int i=0;i<X;i++){
   f[i]=sample(7);
   if(f[i]==i)return false;
   used[f[i]]++;
  }
  for(int i=0;i<X;i++)if(used[i]<2)return false;
  return true;
 }
};
template<int X> using Word=array<uint16_t,Trial<X>::K+X>;
template<int X> vector<Word<X>> orbit(Trial<X> const&t){
 constexpr int K=Trial<X>::K;
 int used[7]={},marks=0;
 for(int j=0;j<K;j++){
  int a=t.a[j],m=t.p[j];
  assert(0<=m && m<128 && !(marks&a) && (a&m)==a && bits(m)+bits(a)==5);
  marks|=a;
  for(int i=0;i<7;i++)used[i]+=(m>>i)&1;
 }
 assert(marks==128-(1<<X));
 for(int i=0;i<X;i++){
  assert(0<=t.f[i] && t.f[i]<7 && t.f[i]!=i);
  used[t.f[i]]++;
 }
 for(int i=0;i<X;i++)assert(used[i]>=2);
 Map s{};iota(s.begin(),s.end(),0);
 vector<Word<X>> out;
 do{
  do{
   Word<X> row{};
   int sign=1;
   permute((1<<X)-1,s,sign);
   for(int i=0;i<K;i++){
    int m=permute(t.p[i],s,sign),a=permute(t.a[i],s,sign);
    row[i]=lookup[m][a];
   }
   for(int i=0;i<X;i++)row[i+K]=pairing[s[i]][s[t.f[i]]];
   if(sign<0)row[0]+=atoms.size();
   out.push_back(row);
  }while(next_permutation(s.begin()+X,s.end()));
 }while(next_permutation(s.begin(),s.begin()+X));
 return out;
}
// Three to five factors in each signed half-word. All residues are
// centered, so 5^5 fits in int16_t and 720*5^9 fits in int32_t.
template<int X> void evaluate(vector<Word<X>> const&col,Values const*vals,int* __restrict sums){
 for(auto const&w:col){
  for(int j=0;j<BATCH;j++){
    int16_t a=vals[w[0]].v[j]*vals[w[1]].v[j]*vals[w[2]].v[j]*vals[w[3]].v[j];
    int16_t b=vals[w[4]].v[j]*vals[w[5]].v[j]*vals[w[6]].v[j];
    if constexpr(Trial<X>::K+X>=8)b*=vals[w[7]].v[j];
    if constexpr(Trial<X>::K+X>=9)b*=vals[w[8]].v[j];
    sums[j]+=a*b;
  }
 }
}
using Matrix=vector<vector<int8_t>>;
// Reduce only at pivots. Every intermediate has absolute value at
// most 5 + 25*number_of_rows.
int rankmod(Matrix &cols,int maxrank){
 int rank=0;

 vector<vector<int8_t>> piv(cols[0].size());
 for(auto &col:cols){

    int n=col.size();
    vector<int> w(col.begin(),col.end());
    for(int i=0;i<n;i++){
      int x=small(w[i]);
      if(!x)continue;
      if(piv[i].empty()){
        swap(col,piv[i]);
        int r=inv(x);
        for(int j=i;j<n;j++)piv[i][j]=small(small(w[j])*r);
        rank++;break;
      }else{
        for(int j=i+1;j<n;j++)w[j]-=x*piv[i][j];
      }
    }
    if(rank==maxrank)break;
 }
 return rank;
}
template<int X>void solve(int N,int M){
 atom_table(X);
 vector<vector<Word<X>>> cols;
 for(int i=0;i<M;i++){
   Trial<X> t;
   while(!t.choose()){}
   cols.push_back(orbit(t));
 }
 int i,previous=0;
 decltype(cols) keep;
 while(cin>>i){
   assert(previous<i && i<=M);
   keep.push_back(move(cols[i-1]));
   previous=i;
 }
 assert(cin.eof() && !keep.empty());
 if constexpr(X==2){
   // Two pairing targets, then five momentum masks. Each form has
   // its own determinant in these five additional sparse columns.
   int extra[][7]={{1,5,39,75,27,43,99},{4,6,23,27,83,43,83},
       {2,2,71,27,23,39,83},{4,3,29,27,27,51,75},{6,2,101,77,53,99,99}};
   for(auto& seed:extra){
     Trial<2> t;
     for(int j=0;j<2;j++)t.f[j]=seed[j];
     for(int j=0;j<5;j++){t.p[j]=seed[j+2];t.a[j]=1<<(j+2);}
     keep.push_back(orbit(t));
   }
 }
 swap(keep,cols);
 M=cols.size();
 Matrix z(M,vector<int8_t>(N));
 int step=28-(6-X)*(7-X)/2;
 int m=BATCH/step;
 vector<Values> vals(2*atoms.size());
 for(int l=0;l<N;l+=m){
  int d=min(N-l,m);
  int signs[BATCH]={};
  for(int i=0;i<d;i++){
    vector<Test> rows=boundary(X);
    assert(int(rows.size())==step);
    for(int r=0;r<step;r++){
      weights(rows[r],vals.data(),i*step+r);
      signs[i*step+r]=rows[r].sign;
    }
  }
  for(int k=0;k<M;k++){
    alignas(64) int sums[BATCH]={};
    evaluate<X>(cols[k],vals.data(),sums);
    for(int i=0;i<d;i++){
      long long y=0;for(int j=0;j<step;j++)y+=signs[i*step+j]*(long long)sums[i*step+j];
      z[k][l+i]=small(y%P);
    }
  }
  if(l%(m*128)==0)cerr<<"processed "<<l+d<<" of "<<N<<" tests"<<endl;
 }
 cout<<rankmod(z,N)<<endl;
}
int main(int argc,char**argv){
 assert(argc==4);
 int x=atoi(argv[1]),n=atoi(argv[2]),m=atoi(argv[3]);
 assert(0<n && n<=8000 && 0<m && m<=30000);
 if(x==6)solve<6>(n,m);
 else if(x==4)solve<4>(n,m);
 else if(x==2)solve<2>(n,m);
 else return 1;
}
