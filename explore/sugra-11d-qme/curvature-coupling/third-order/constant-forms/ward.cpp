#define ONLY_SYMBOLS
#include "symbols.cpp"
#include <unordered_set>
#include <limits>
namespace base{
#define main unused
#include "../assembly.cpp"
#undef main
}
using LL=long long;
using Big=__int128_t;
struct Term{
 Input t;
 int sign;
};
// Constant f on a vector wave, retaining the vector order for all
// surviving slots. The new two-form precedes the other two-forms.
vector<Term> down(const Input&t,int x){
 vector<Term> out;
 auto [a,b]=t[7];
 for(int i=0;i<x;i++){
  Input u{};int m=0;
  for(int j=0;j<x;j++)if(j!=i)u[m++]=t[j];
  u[m].p=t[i].p;
  int c=dot(t[i].u,a),d=dot(t[i].u,b);
  for(int k=0;k<5;k++)u[m].u[k]=c*b[k]-d*a[k];
  for(int j=x;j<7;j++)u[j]=t[j];
  out.push_back({u,i%2?-1:1});
 }
 return out;
}
// f wedge F makes a vector, inserted at the front.
vector<Term> up(const Input&t,int x){
 vector<Term> out;
 for(int i=x;i<7;i++){
  Input u{};int m=1;
  for(int j=0;j<7;j++)if(j!=i)u[m++]=t[j];
  u[0].p=t[i].p;
  for(int k=0;k<5;k++){
   V b{};b[k]=1;
   u[0].u[k]=det5({b,t[7].p,t[7].u,t[i].p,t[i].u});
  }
  assert(dot(u[0].u,u[0].p)==0);
  out.push_back({u,1});
 }
 return out;
}
V convert(base::B p){
 V z;
 for(int j=0;j<5;j++){z[j]=p[j];assert(z[j]==p[j]);}
 return z;
}
vector<Term> differential(const base::Waves&p,const base::Waves&u,const base::B&c){
 vector<Term> out;
 auto push=[&](base::Waves a,base::Waves b,base::B h,int sg){
  Input t{};
  for(int i=0;i<6;i++){
   t[i]={convert(a[i]),convert(b[i])};
   assert(dot(t[i].p,t[i].u)==0);
  }
  t[6]={convert(base::mul(base::total(a,6),-1)),convert(h)};
  out.push_back({t,sg});
 };
 for(int i=0;i<7;i++){
  base::Waves a{},b{};
  int r=0;LL s=0;
  for(int j=0;j<7;j++)if(i!=j){s+=base::prod(p[j],u[i]);a[r]=p[j];b[r++]=u[j];}
  push(a,b,base::plusv(base::mul(c,s),base::mul(p[i],-base::prod(c,u[i]))),i%2?-1:1);
  for(int j=i+1;j<7;j++){
   r=1;
   for(int h=0;h<7;h++)if(h!=i&&h!=j){a[r]=p[h];b[r++]=u[h];}
   a[0]=base::plusv(p[i],p[j]);
   b[0]=base::plusv(base::mul(u[j],base::prod(p[j],u[i])),
                    base::mul(u[i],-base::prod(p[i],u[j])));
   push(a,b,c,(i+j)%2?-1:1);
  }
 }
 return out;
}
template<int X>
struct Basis{
 using Layer=Space<X,7>;
 using Col=typename Layer::Col;
 static constexpr int k=Layer::K+X;
 Layer space;
 vector<Col> cols;
 void read(){
  int n,id;cin>>n;
  rng.seed(6365);int serial=0;
  for(int i=0;i<n;i++){
   cin>>id;assert(id>=serial);
   while(serial<id){space.generate(serial);serial++;}
   cols.push_back(space.generate(serial++));
  }
  assert(cin);
 }
 vector<Big> evaluate(const vector<Term>&terms){
  const int atoms=space.table.atoms.size();
  vector<Big> res(cols.size());
  vector<int> v(2*atoms);
  for(auto const&t:terms){
   space.table.evaluate(t.t,[&](int i,int y){v[i]=y;v[i+atoms]=-y;});
   for(size_t i=0;i<cols.size();i++){
    Big sum=0;
    for(auto const&word:cols[i]){
     Big z=v[word[0]];
     for(int j=1;j<k;j++)z*=v[word[j]];
     sum+=z;
    }
    res[i]+=t.sign*sum;
   }
  }
  return res;
 }
};
void write(const vector<Big>&row){
 for(Big z:row){
  LL y=z;assert(y==z);cout<<y<<' ';
 }
}
template<int M>
void process(int n){
 Basis<M-1> first;first.read();
 if constexpr(M==7){
  mt19937 r(2100);
  for(int i=0;i<390;i++){
   base::Waves p{},u{};base::B c{};
   base::random_waves(r,p,u,7,c);
   write(first.evaluate(differential(p,u,c)));cout<<base::square(p,u,c)<<'\n';
  }
  rng.seed(71203);
  for(int i=0;i<n;i++){write(first.evaluate(down(sample(M),M)));cout<<"0\n";}
 }else{
  Basis<M+1> second;second.read();
  rng.seed(71203);
  for(int i=0;i<n;i++){
   Input t=sample(M);
   write(first.evaluate(down(t,M)));write(second.evaluate(up(t,M)));cout<<'\n';
  }
 }
}
int main(int argc,char**argv){
 assert(argc==3);int m=atoi(argv[1]),n=atoi(argv[2]);
 if(m==7)process<7>(n);
 if(m==5)process<5>(n);
 if(m==3)process<3>(n);
 if(m==1)process<1>(n);
}
