// SL(5) determinant tensors with transverse vector and closed form waves.
// Uses the signed-mask and batched rank method of relative12/seven.cpp.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <limits>
#include <random>
#include <string>
#include <vector>
#include <type_traits>
using namespace std;
constexpr int prime=11;
inline int small(int x) {int z=x%prime;return z>5?z-11:z< -5?z+11:z;}
int inv(int x){for(int i=1;i<=10;i++)if(small(i*x)==1)return small(i);abort();}
using V=array<int,5>;
struct Wave{V p,u;};
using Input=array<Wave,8>;
using Map=array<int,8>;
struct Atom{int p,a,i,j;};
constexpr int BATCH=192,MAX=4096;
struct alignas(64) Values{int16_t v[BATCH];};
int bits(int i){return __builtin_popcount(i);}
int parity(int i){return __builtin_parity(i);}
int mask(int m){return (1<<m)-1;}
int dot(const V&a,const V&b){return inner_product(a.begin(),a.end(),b.begin(),0);}
int det5(const array<V,5>&a){
 int d[32]={1};
 for(int t=1;t<32;t++){
  int h=bits(t)-1;
  for(int q=t;q;q&=q-1){
   int j=__builtin_ctz(q);
   d[t]+=(parity(t>>(j+1))?-1:1)*a[h][j]*d[t^(1<<j)];
  }
 }
 return d[31];
}
mt19937 rng;
int random_int(int n){return rng()%n;}
int signed_int(){return random_int(3)-1;}
Input sample(int x){
 Input t{};
 for(int i=0;i<5;i++)t[i].p[i]=1;
 for(int j=0;j<5;j++){t[5].p[j]=random_int(5)-2;t[6].p[j]=-1-t[5].p[j];}
 if(t[5].p==V{} || t[6].p==V{})return sample(x);
 for(int i=0;i<7;i++) {
  auto&[p,u]=t[i];
  do{
   u={};
   if(i>=x||i<5){
    for(int&h:u)h=signed_int();
    if(i<x)u[i]=0;
   }else{
    for(int k=0;k<2;k++){
     int j=random_int(5),l=random_int(5);u[j]+=p[l];u[l]-=p[j];
    }
   }
  }while(u==V{});
  if(i<x)assert(!dot(p,u));
 }
 for(int j=0;j<5;j++){t[7].p[j]=signed_int();t[7].u[j]=signed_int();}
 return t;
}
int permute(int m,const Map&s,int&sign){
 int u=0;
 for(int i=0;i<8;i++)if(m>>i&1){
  if(parity(u>>s[i]))sign=-sign;
  u|=1<<s[i];
 }
 return u;
}
struct Table{
 vector<Atom> atoms;
 int index[256][256]={},pairing[7][16]={};
 int x,n;
 Table(int xx,int nn):x(xx),n(nn){
  for(int a=0;a<=mask(n);a++)if(!(a&mask(x))&&bits(a)<=5)
   for(int p=0;p<=mask(n);p++)if(bits(a)+bits(p)==5){
    index[p][a]=atoms.size();atoms.push_back({p,a,-1,-1});
   }
  for(int i=0;i<x;i++)for(int j=0;j<8+n;j++)if(i!=j&&(j<n||j>=8+x)){
   pairing[i][j]=atoms.size();atoms.push_back({0,0,i,j});
  }
  assert(atoms.size()<MAX);
 }
 template<class F>void evaluate(const Input&t,F put){
  int k=0;
  for(auto a:atoms){
   int y;
   if(a.i>=0)y=dot(t[a.i].u,a.j<8?t[a.j].p:t[a.j-8].u);
   else{
    array<V,5> d{};int j=0;
    for(int i=0;i<8;i++)if(a.p>>i&1)d[j++]=t[i].p;
    for(int i=0;i<8;i++)if(a.a>>i&1)d[j++]=t[i].u;
    y=det5(d);
   }
   put(k++,y);
  }
 }
};
struct Trial{
 Map f{},p{},a{};
 bool choose(int x,int n,int k){
  f={};a={};p={};
  for(int i=x;i<n;i++){
   int t=random_int(k);if(bits(a[t])==2)return false;
   a[t]|=1<<i;p[t]=a[t];
  }
  // Assign the required derivative orders, then the remaining positions.
  int num=5*k-2*(n-x)+x;
  vector<int> bag;
  for(int i=0;i<7;i++){
   bag.push_back(i);
   if(i<x)bag.push_back(i);
  }
  assert(int(bag.size())<=num);
  while(int(bag.size())<num)bag.push_back(random_int(7));
  while(num){
   int t=random_int(num);
   swap(bag[t],bag[--num]);
  }
  for(int i=0;i<x;i++){
   f[i]=bag[num++];if(f[i]==i)return false;
  }
  for(int t=0;t<k;t++)while(bits(a[t])+bits(p[t])<5){
   int z=bag[num++];if(p[t]>>z&1)return false;
   p[t]|=1<<z;
  }
  assert(num==int(bag.size()));
  return true;
 }
};
template<int X, int N> struct Space{
 static constexpr int K=(10+N-7-X)/2;
 static_assert(K*2==10+N-7-X);
 using Word=array<uint16_t,K+X>;
 using Col=vector<Word>;
 Table table{X,N};
 Col orbit(const Trial&t){
  int marks=0;Map used{};
  for(int j=0;j<K;j++){
   int a=t.a[j],m=t.p[j];
   assert(0<=m&&m<=mask(N)&&!(marks&a)&&(a&m)==a&&bits(a)+bits(m)==5&&((a^m)&128)==0);
   marks|=a;for(int i=0;i<7;i++)used[i]+=(m>>i)&1;
  }
  assert(marks==mask(N)-mask(X));
  for(int i=0;i<X;i++){
   assert(0<=t.f[i]&&t.f[i]<7&&t.f[i]!=i);used[t.f[i]]++;
  }
  for(int i=0;i<7;i++)assert(used[i]>=2);
  Map s{};iota(s.begin(),s.end(),0);Col col;
  do{
   do{
    int sign=1;permute(mask(X),s,sign);Word w{};
    for(int j=0;j<K;j++){
     int p=permute(t.p[j],s,sign),a=permute(t.a[j],s,sign);
     w[j]=table.index[p][a];
    }
    for(int i=0;i<X;i++)w[i+K]=table.pairing[s[i]][s[t.f[i]]];
    if(sign<0)w[0]+=table.atoms.size();
    col.push_back(w);
   }while(next_permutation(s.begin()+X,s.begin()+7));
  }while(next_permutation(s.begin(),s.begin()+X));
  return col;
 }
 // Select up to three opened two-form pairs. Pair exchanges are
 // explicitly antisymmetrized and the remaining pairs stay in minors.
 Col opened(int v){
  array<int,30> word{};Map posA{},posB{};
  int nopen=1+random_int(min(v,N-X));
  Map order{};iota(order.begin(),order.end(),0);
  for(int i=0;i<nopen;i++)swap(order[X+i],order[X+i+random_int(N-X-i)]);
  while(true){
   fill(word.begin(),word.end(),-1);
   Map count{};
   bool bad=false;
   for(int i=X+nopen;i<N;i++){
    int j=random_int(K);
    if(count[j]>=4){bad=true;break;}
    word[5*j+count[j]++]=order[i];
    word[5*j+count[j]++]=order[i]+8;
   }
   if(bad)continue;
   vector<int> bag;
   for(int i=0;i<7;i++){
    bag.push_back(i);if(i<X)bag.push_back(i);
   }
   int extra=5*K+X-2*(N-X)-int(bag.size());
   for(int i=0;i<extra;i++)bag.push_back(random_int(7));
   // Open letters use distinct tags to track the correct momentum.
   for(int i=0;i<nopen;i++){bag.push_back(16+i);bag.push_back(24+i);}
   for(int i=0;i<5*K+X;i++)if(word[i]<0){
    int j=random_int(bag.size()),b=bag[j];
    bag[j]=bag.back();bag.pop_back();
    if(b>=24)posB[b-24]=i,b=order[X+b-24]+8;
    else if(b>=16)posA[b-16]=i,b=order[X+b-16];
    word[i]=b;
   }
   for(int i=0;i<nopen;i++)
    if(posA[i]<5*K&&posA[i]/5==posB[i]/5)bad=true;
   if(!bad)break;
  }
  Col out;
  for(int sub=0;sub<(1<<nopen);sub++){
   auto y=word;
   for(int i=0;i<nopen;i++)if(sub>>i&1)swap(y[posA[i]],y[posB[i]]);
   int sg=parity(sub)?-1:1;Map p{},a{};bool bad=false;
   for(int j=0;j<K;j++){
    unsigned m=0;
    for(int k=0;k<5;k++){
     int t=y[5*j+k];if(m>>t&1)bad=true;
     if(parity(m>>t))sg=-sg;
     m|=1<<t;
    }
    p[j]=m&255;a[j]=m>>8;
   }
   for(int j=0;j<X;j++)if(y[5*K+j]==j)bad=true;
   if(bad)continue;
   Map s{};iota(s.begin(),s.end(),0);
   do{
    do{
     int sign=sg;permute(mask(X),s,sign);Word w{};
     for(int j=0;j<K;j++){
      int m=permute(p[j],s,sign),b=permute(a[j],s,sign);
      w[j]=table.index[m][b];
     }
     for(int i=0;i<X;i++){
      int k=y[5*K+i];w[i+K]=table.pairing[s[i]][s[k&7]+(k&8)];
     }
     if(sign<0)w[0]+=table.atoms.size();
     out.push_back(w);
    }while(next_permutation(s.begin()+X,s.begin()+7));
   }while(next_permutation(s.begin(),s.begin()+X));
  }
  return out;
 }
 Col generate(int serial){
  static constexpr int threshold=(X==0||X==4||X==6||X==7)?10000:(X==2?1400:X==5?6100:X==3?10100:2000);
  if(serial<threshold){
   Trial t;while(!t.choose(X,N,K)){}
   return orbit(t);
  }
  Col out;
  while(out.empty())out=opened(serial<threshold+2000?1:3);
  return out;
 }
 // For seven vector arguments a full orbit can have 5040 terms of
 // magnitude 5^9 each. The other runs fit in a signed 32-bit accumulator.
 using Sum=conditional_t<X==7,int64_t,int32_t>;
 static void evaluate(const Col&col,const Values*val,Sum* __restrict sum){
  for(auto const&w:col)
   for(int i=0;i<BATCH;i++){
    int16_t a=val[w[0]].v[i]*val[w[1]].v[i]*val[w[2]].v[i]*val[w[3]].v[i];
    int16_t b=val[w[4]].v[i];
    if constexpr(K+X>=6)b*=val[w[5]].v[i];
    if constexpr(K+X>=7)b*=val[w[6]].v[i];
    if constexpr(K+X>=8)b*=val[w[7]].v[i];
    if constexpr(K+X>=9)b*=val[w[8]].v[i];
    sum[i]+=a*b;
   }
 }
 void rank(int rows,int maxcols,int target){
  vector<Values> values(2*table.atoms.size()*((rows+BATCH-1)/BATCH));
  rng.seed(71203);
  auto block=[&](int i){return &values[(i/BATCH)*2*table.atoms.size()];};
  for(int i=0;i<rows;i++){
   auto v=block(i);
   table.evaluate(sample(X),[&](int k,int x){
    v[k].v[i%BATCH]=small(x);v[k+table.atoms.size()].v[i%BATCH]=-small(x);
   });
  }
  rng.seed(6365);
  vector<vector<int8_t>> pivots(rows);int rank=0;
  vector<int> z(rows);vector<int> chosen;
  for(int n=0;n<maxcols;n++){
   Col col=generate(n);
   long long bound=col.size();for(int j=0;j<K+X;j++)bound*=5;
   assert(bound<=numeric_limits<Sum>::max());
   for(int i=0;i<rows;i+=BATCH){
    alignas(64) Sum sum[BATCH]={};evaluate(col,block(i),sum);
    for(int j=0;j<BATCH&&i+j<rows;j++)z[i+j]=small(sum[j]%prime);
   }
   for(int i=0;i<rows;i++){
    int y=small(z[i]);if(!y)continue;
    if(pivots[i].empty()){
     int r=inv(y);pivots[i].resize(rows);
     for(int j=i;j<rows;j++)pivots[i][j]=small(small(z[j])*r);
     rank++;chosen.push_back(n);break;
    }else{
     int* __restrict a=z.data();const int8_t* __restrict b=pivots[i].data();
     for(int j=i+1;j<rows;j++)a[j]-=y*b[j];
    }
   }
   if(rank==target)break;
  }
  cout<<X<<" "<<N<<" "<<rank<<endl;
  for(int i:chosen)cout<<i<<" ";
  cout<<endl;
 }
};
template<int X>void run(int rows,int maxcols,int target){
 if constexpr(X%2)Space<X,8>().rank(rows,maxcols,target);
 else Space<X,7>().rank(rows,maxcols,target);
}
#ifndef ONLY_SYMBOLS
int main(int argc,char**argv){
 assert(argc==5);
 int x=atoi(argv[1]),rows=atoi(argv[2]),maxcols=atoi(argv[3]),target=atoi(argv[4]);
 #define run_case(X) if(x==X)run<X>(rows,maxcols,target)
 run_case(0);run_case(1);run_case(2);run_case(3);run_case(4);run_case(5);run_case(6);run_case(7);
}

#endif
