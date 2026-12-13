// Relative current contractions use the independent degree-six orbit list.
// Adapted from notes/reviews/2026-12-13-odd-current.cpp.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <random>
#include <unordered_set>
#include <vector>
using namespace std;
using Map = array<int,6>;
struct Word {
    int a, b, left, right, parity;
};
using Orbit = vector<Word>;

int image(int mask,const Map &p,int q,int &sign){
    int out=0;
    for(int i=q-1;i>=0;i--) if(mask>>i&1) {
        if(__builtin_popcount(out & ((1<<p[i])-1))&1) sign=-sign;
        out|=1<<p[i];
    }
    return out;
}
int label(Word w){
    return ((w.a*64+w.b)*216+w.left)*216+w.right;
}
Word change(int a,int b,const Map &f,const Map &p,int q) {
    Map g{};
    for(int i=0;i<q;i++) g[p[i]]=p[f[i]];
    Word w{};
    w.parity=1;
    image((1<<q)-1,p,q,w.parity);
    w.a=image(a,p,q,w.parity);
    w.b=image(b,p,q,w.parity);
    w.left=g[0]+6*g[1]+36*g[2];
    w.right=g[3]+6*g[4]+36*g[5];
    return w;
}

vector<Orbit> orbits(int q,int cur){
    vector<Orbit> ans;
    unordered_set<int> seen;
    Map p{};
    iota(p.begin(),p.end(),0);
    int maps=1;
    for(int i=0;i<q;i++) maps*=q;
    for(int key=0;key<maps;key++){
        Map f{},count{};
        bool bad=false;
        int z=key;
        for(int i=0;i<q;i++){
            f[i]=z%q; z/=q;
            count[f[i]]++;
            bad|=f[i]==i;
        }
        if(bad) continue;
        for(int a=0;a<(1<<q);a++)if(__builtin_popcount(a)==5)
        for(int b=0;b<(1<<q);b++)if(__builtin_popcount(b)==5-cur){
            bool valid=true;
            for(int i=0;i<q;i++) valid&=count[i]+(a>>i&1)+(b>>i&1)>=2;
            if(!valid) continue;
            int first=label(change(a,b,f,p,q));
            if(seen.count(first)) continue;
            Orbit orbit;
            do{
                Word w=change(a,b,f,p,q);
                if(w.parity<0 && label(w)==first) valid=false;
                if(seen.insert(label(w)).second) orbit.push_back(w);
            }while(next_permutation(p.begin(),p.begin()+q));
            if(valid) ans.push_back(move(orbit));
        }
    }
    return ans;
}


#include <string>
#include <limits>
using I=long long;
using W=__int128_t;
using R=vector<I>;
using B=array<I,5>;
using Five=array<B,5>;
using Waves=array<B,9>;
I prod(B p,B u){return inner_product(p.begin(),p.end(),u.begin(),I(0));}
B mul(B p,I x){for(auto&v:p)v*=x;return p;}
B plusv(B a,B b){for(int i=0;i<5;i++)a[i]+=b[i];return a;}
I det5(const Five&a){
 I d[32]={1};
 for(int t=1;t<32;t++){
   int h=__builtin_popcount(t)-1;
   for(int k=0;k<5;k++)if(t>>k&1)
     d[t]+=((__builtin_popcount(t>>(k+1))%2)?-1:1)*a[h][k]*d[t^(1<<k)];
 }
 return d[31];
}
B e(int i){B v{};v[i]=1;return v;}
B total(const Waves&p,int m){
 B z{};for(int i=0;i<m;i++)z=plusv(z,p[i]);return z;
}
B current(const Waves&p,const Waves&u){
 Five d{},a{};
 for(int i=0;i<4;i++){
   d[i]=p[i];
   for(int j=0;j<4;j++)a[i][j]=prod(p[i],u[j]);
 }
 a[4][4]=1;I t=det5(a);
 B r{};
 if(t)for(int i=0;i<5;i++){d[4]=e(i);r[i]=t*det5(d);}
 return r;
}
// K is the orbit sum of two minors times six pairings. One minor
// uses the test covector unless evaluating the scalar witnesses.
void accumulate_p(const Waves&p,const Waves&u,const B&c,I mult,
                  const vector<Orbit>&cols,R&row,int scalar=0){
 if(!mult)return;
 I pair[6][6],L[216],R0[216],det[64]={},aux[64]={};
 for(int i=0;i<6;i++)for(int j=0;j<6;j++)pair[i][j]=prod(p[j],u[i]);
 for(int i=0;i<216;i++){
    L[i]=pair[0][i%6]*pair[1][(i/6)%6]*pair[2][i/36];
    R0[i]=pair[3][i%6]*pair[4][(i/6)%6]*pair[5][i/36];
 }
 for(int i=0;i<64;i++)if(__builtin_popcount(i)==5||__builtin_popcount(i)==4){
   Five d{};int n=0;
   for(int k=0;k<6;k++)if(i>>k&1)d[n++]=p[k];
   if(n==5){det[i]=det5(d);if(scalar)aux[i]=det[i];}
   if(n==4&&!scalar){d[4]=c;aux[i]=det5(d);}
 }
 for(int j=0;j<int(cols.size());j++){
   W z=0;
   for(Word w:cols[j])if(det[w.a]&&aux[w.b]&&L[w.left]&&R0[w.right])
      z+=W(w.parity)*det[w.a]*aux[w.b]*L[w.left]*R0[w.right];
   W a=row[j]+mult*z;
   assert(a>=numeric_limits<I>::min()&&a<=numeric_limits<I>::max());
   row[j]=a;
 }
}
// CE action on the output and all 21 brackets of vector inputs.
void diff(const Waves&p,const Waves&u,const B&c,const vector<Orbit>&cols,R&row){
 for(int i=0;i<7;i++){
    Waves a{},b{};
    int r=0;I s=0;
    for(int j=0;j<7;j++)if(i!=j){s+=prod(p[j],u[i]);a[r]=p[j];b[r++]=u[j];}
    B mark=plusv(mul(c,s),mul(p[i],-prod(c,u[i])));
    accumulate_p(a,b,mark,i%2?-1:1,cols,row);
    for(int j=i+1;j<7;j++){
       r=1;
       for(int h=0;h<7;h++)if(h!=i&&h!=j){a[r]=p[h];b[r++]=u[h];}
       a[0]=plusv(p[i],p[j]);
       b[0]=plusv(mul(u[j],prod(p[j],u[i])),mul(u[i],-prod(p[i],u[j])));
       assert(!prod(a[0],b[0]));
       accumulate_p(a,b,c,(i+j)%2?-1:1,cols,row);
    }
 }
}
int sign(int mask,int n){
 int s=0;for(int i=0;i<n;i++)if(mask>>i&1)s+=i;
 s-=__builtin_popcount(mask)*(__builtin_popcount(mask)-1)/2;
 return s%2?-1:1;
}
void split(const Waves&p,const Waves&u,int n,int mask,Waves&a,Waves&b,Waves&x,Waves&y){
 int i=0,j=1;
 for(int h=0;h<n;h++){
   if(mask>>h&1){a[i]=p[h];b[i++]=u[h];}
   else{x[j]=p[h];y[j++]=u[h];}
 }
 x[0]=total(a,i);
}
I square(const Waves&p,const Waves&u,const B&c){
 I z=0;
 for(int k=0;k<128;k++)if(__builtin_popcount(k)==4){
   Waves a{},b{},x{},y{};
   split(p,u,7,k,a,b,x,y);
   y[0]=current(a,b);
   if(y[0]!=B{})z+=sign(k,7)*prod(c,current(x,y));
 }
 return z;
}
void random_waves(mt19937&r,Waves&p,Waves&u,int n,B&c){
 for(int i=0;i<n;i++){
   do{
     p[i]={};u[i]={};
     for(auto&v:p[i])v=int(r()%3)-1;
     for(int j=0;j<2;j++){
       int a=r()%5,b=r()%5;
       u[i][a]+=p[i][b];u[i][b]-=p[i][a];
     }
   }while(u[i]==B{});
   assert(!prod(p[i],u[i]));
 }
 for(auto&v:c)v=int(r()%3)-1;
}
void print(int flag,const R&r,I z=0){
 cout<<flag;for(auto i:r)cout<<" "<<i;
 cout<<" "<<z<<"\n";
}

// Test all output directions by enough alternating invariant columns.
struct MarkedWord{
 uint8_t left, right;
 int8_t parity;
 uint16_t part, rest;
};
using Marked=vector<MarkedWord>;
vector<Marked> certificates(){
 mt19937 rng(320867);
 vector<Marked> answer;
 array<int,7> labels{},f{};
 iota(labels.begin(),labels.end(),0);
 while(answer.size()<630){
   int a=0,b=0;
   while(__builtin_popcount(a)<5)a|=1<<(rng()%7);
   while(__builtin_popcount(b)<4)b|=1<<(rng()%7);
   int count[7]={};
   for(int i=0;i<7;i++){
     f[i]=(i+1+rng()%6)%7;
     count[f[i]]++;
   }
   bool ok=true;
   for(int i=0;i<7;i++)ok &= count[i]+(a>>i&1)+(b>>i&1)>=2;
   if(!ok)continue;
   Marked v;
   do{
     int sg=1;
     auto rename=[&](int mask){
       int seen=0;
       for(int i=6;i>=0;i--)if(mask>>i&1){
         if(__builtin_popcount(seen & ((1<<labels[i])-1))%2)sg=-sg;
         seen|=1<<labels[i];
       }
       return seen;
     };
     rename(127);
     int A=rename(a),B=rename(b),j[7];
     for(int i=0;i<7;i++)j[labels[i]]=labels[f[i]];
     int g=j[0]+7*j[1]+49*j[2],h=j[3]+7*j[4]+49*j[5]+343*j[6];
     v.push_back({uint8_t(A),uint8_t(B),int8_t(sg),uint16_t(g),uint16_t(h)});
   }while(next_permutation(labels.begin(),labels.end()));
   answer.push_back(move(v));
 }
 return answer;
}
R evaluate_output(const Waves&p,const Waves&u,const B&c,const vector<Marked>&cols){
 I d[128]={},pair[7][7],l[343],r[2401];
 for(int i=0;i<128;i++)if(__builtin_popcount(i)==4||__builtin_popcount(i)==5){
    Five w{};int k=0;
    for(int j=0;j<7;j++)if(i>>j&1)w[k++]=p[j];
    if(k==4)w[4]=c;
    d[i]=det5(w);
 }
 for(int i=0;i<7;i++)for(int j=0;j<7;j++)pair[i][j]=prod(p[j],u[i]);
 for(int i=0;i<343;i++)l[i]=pair[0][i%7]*pair[1][(i/7)%7]*pair[2][i/49];
 for(int i=0;i<2401;i++)r[i]=pair[3][i%7]*pair[4][(i/7)%7]*pair[5][(i/49)%7]*pair[6][i/343];
 R values;
 for(auto &col:cols){
    I z=0;
    for(auto w:col)z+=w.parity*d[w.left]*d[w.right]*l[w.part]*r[w.rest];
    values.push_back(z);
 }
 return values;
}

void solve(){
 auto cert=certificates();
 auto cols=orbits(6,1),scalar=orbits(6,0);
 mt19937 rng(2100);
 for(int j=0;j<390;j++){
   Waves p{},u{};B c{};
   random_waves(rng,p,u,7,c);
   print(3,evaluate_output(p,u,c,cert));
   R row(cols.size());
   diff(p,u,c,cols,row);print(0,row,square(p,u,c));
 }
 for(int j=0;j<95;j++){
   Waves p{},u{};B c{};
   random_waves(rng,p,u,6,c);
   R r(cols.size()),s(scalar.size());
   accumulate_p(p,u,total(p,6),1,cols,r);
   accumulate_p(p,u,c,1,scalar,s,1);
   print(1,r);print(2,s);
 }
}
// First insert the four-current in the six-current. In the reverse
// order apply the transpose of the outer four-current to the mark.
void compose(const Waves&p,const Waves&u,const B&c,const vector<Orbit>&cols,R&first,R&second){
 for(int k=0;k<512;k++)if(__builtin_popcount(k)==4||__builtin_popcount(k)==6){
   Waves a{},b{},x{},y{};
   split(p,u,9,k,a,b,x,y);
   if(__builtin_popcount(k)==4){
      y[0]=current(a,b);
      if(y[0]!=B{})accumulate_p(x,y,c,sign(k,9),cols,first);
   }else{
      B mark{};
      for(int i=0;i<5;i++){y[0]=e(i);mark[i]=prod(c,current(x,y));}
      if(mark!=B{})accumulate_p(a,b,mark,sign(k,9),cols,second);
   }
 }
}
int main(int argc,char**argv){
 if(argc==1){solve();return 0;}
 if(string(argv[1])=="--labels"){
   for(auto&col:orbits(6,1)){
     auto v=col.front();
     cout<<v.a<<" "<<v.b<<" "<<v.left<<" "<<v.right<<" "<<col.size()<<"\n";
   }
   return 0;
 }
 auto all=orbits(6,1);
 int n;cin>>n;
 vector<Orbit> cols;
 for(int j=0;j<n;j++){int k;cin>>k;cols.push_back(all.at(k));}
 Waves p{},u{};
 B c=e(0);
 int m;cin>>m;
 for(int i=0;i<m;i++){
   for(auto&v:p)for(auto &z:v)cin>>z;
   for(auto&v:u)for(auto &z:v)cin>>z;
   assert(cin);
   for(int j=0;j<9;j++)assert(!prod(p[j],u[j]));
   R a(cols.size()),b(cols.size());
   compose(p,u,c,cols,a,b);
   for(auto k:a)cout<<k<<' ';
   for(auto k:b)cout<<k<<' ';
   cout<<'\n';
 }
}
