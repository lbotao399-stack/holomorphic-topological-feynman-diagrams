#include <algorithm>
#include <array>
#include <cassert>
#include <vector>
#include <cstdint>
#include <unordered_map>
#include <numeric>
#include <random>
#include <iostream>
using namespace std;
using U=uint64_t;
constexpr int p=1009,d=3;
int mod(long long a){int r=a%p;return r<0?r+p:r;}
U mix(U x){x^=x>>29;x*=0xbf58476d1ce4e5b9ULL;x^=x>>31;x*=0x94d049bb133111ebULL;x^=x>>29;return x;}
int inv(int x){int z=1;for(int k=p-2;k;k/=2,x=mod(x*x))if(k&1)z=mod(z*x);return z;}
struct Mat{
 int x[d][d]={};
 Mat operator*(const Mat& b)const{
   Mat a;
   for(int i=0;i<d;i++)for(int j=0;j<d;j++){
      int s=0;
      for(int k=0;k<d;k++)s+=x[i][k]*b.x[k][j];
      a.x[i][j]=mod(s);
   }return a;
 }
 void add(const Mat& b,int sign){
   for(int i=0;i<d;i++)for(int j=0;j<d;j++)x[i][j]=mod(x[i][j]+sign*b.x[i][j]);
 }
 int tr()const{int s=0;for(int j=0;j<d;j++)s+=x[j][j];return mod(s);}
};
struct Hash{template<typename T> size_t operator()(const T&k)const{U u=0;for(auto t:k)u=2017*u+t;return mix(u);}};
using Word=unsigned short;
using Block=array<Word,10>;
struct Test{
 int tag;
 unordered_map<Word,Mat> letters;
 unordered_map<Block,Mat,Hash> words;
 Mat single(Word w){
   auto [it,fresh]=letters.try_emplace(w);
   if(fresh){
     Mat &m=it->second;
     if(w<16){
       for(int i=0;i<d;i++)for(int j=0;j<d;j++)m.x[i][j]=mix(10000ULL*tag+100*w+10*i+j)%p;
     }else{
       auto a=single(w&15),b=single(w>>4);
       m=a*b;m.add(b*a,-1);
     }
   }return it->second;
 }
 Mat sym(Block b){
   auto [it,fresh]=words.try_emplace(b);
   if(fresh){
     Mat &m=it->second;
     int n=0;
     while(n<10&&b[n])n++;
     if(!n){for(int j=0;j<d;++j)m.x[j][j]=1;}
     else{
       for(int j=0;j<n;){
         int i=j;while(j<n&&b[i]==b[j])++j;
         Block c=b;
         for(int k=i;k+1<n;++k)c[k]=c[k+1];
         c[n-1]=0;
         m.add(sym(c)*single(b[i]),j-i);
       }
     }
   }return it->second;
 }
};
using Val=array<int,16>;
using Position=array<Block,2>;
using Terms=unordered_map<Position,int,Hash>;
struct PH { size_t operator()(const Position&x)const{return mix(Hash{}(x[0]))^Hash{}(x[1]);}};
using M=unordered_map<Position,int,PH>;
int digit(char c){return c<='9'?c-'0':c-'a'+10;}
char hexlab(int i){return i<10?i+'0':i-10+'a';}
struct Plan{
 vector<int> len,perm;
 string str()const{string x;for(int i:len)x+=hexlab(i);x+='/';for(int i:perm)x+=hexlab(i);return x;}
};
struct Young{
 vector<int> lab,base,ht;
 Young(string s){
   for(int j=0;j<digit(s[0]);++j){
     base.push_back(lab.size());int h=0;
     for(auto u:s)if(digit(u)>j)lab.push_back(++h);
     ht.push_back(h);
   }
   assert(lab.size()==16);
 }
 void emit(const Plan&a,int sign,M&f){
   Word w[14];int pos=0;
   for(int j=0;j<14;++j){
     int n=a.len[j],u=0;for(int r=0;r<n;++r)u|=lab[a.perm[pos++]]<<(4*r);
     if(n>1){
       int l=(u>>(4*n-8))&15,h=u>>(4*n-4);
       if(l==h)return;
       if(l>h){u^=((l^h)*17)<<(4*n-8);sign=-sign;}
     }
     w[j]=u;
     if(j<8&&j%2==1&&w[j]==w[j-1])return;
   }
   for(int m=0;m<16;++m){
     Position q{};
     for(int r=0;r<4;++r){int v=(m>>r)&1;
       q[0][r]=w[2*r+v];q[1][r]=w[2*r+1-v];
     }
     for(int r=4;r<10;++r)q[0][r]=w[4+r];
     sort(q[0].begin(),q[0].end());sort(q[1].begin(),q[1].begin()+4);
     f[q]+=__builtin_parity(m)?-sign:sign;
   }
 }
 void walk(const Plan&a,int i,int sign,M&f){
   if(i>=ht.size()||ht[i]==1){emit(a,sign,f);return;}
   int b=base[i],h=ht[i];
   auto go=[&](auto&&self,int j,int z)->void{
      if(j==h-1){walk(a,i+1,z,f);return;}
      for(int r=j;r<h;r++){swap(lab[b+j],lab[b+r]);self(self,j+1,r==j?z:-z);swap(lab[b+j],lab[b+r]);}
   };
   go(go,0,sign);
 }
};
int main(int argc,char**argv){
 bool replay=argc>1;
 string name;int need;
 mt19937 rng(669);
 while(cin>>name>>need){
   Young y(name);Test t[16];for(int j=0;j<16;j++)t[j].tag=19+j;
   Val piv[16]{};vector<string> list;int count=0;
   while(list.size()<need&&count<1500){
     ++count;Plan a;a.len.assign(14,1);a.perm.resize(16);
     if(replay){
       string s;cin>>s;assert(s.size()==31&&s[14]=='/');
       for(int j=0;j<14;j++)a.len[j]=digit(s[j]);
       for(int j=0;j<16;j++)a.perm[j]=digit(s[j+15]);
       vector<int> z=a.perm;sort(z.begin(),z.end());for(int j=0;j<16;j++)assert(z[j]==j);
       assert(*min_element(a.len.begin(),a.len.end())>0&&accumulate(a.len.begin(),a.len.end(),0)==16);
     }else{
       int j=rng()%14;++a.len[j];++a.len[rng()%2?j:rng()%14];
       iota(a.perm.begin(),a.perm.end(),0);for(int k=16;k>1;--k)swap(a.perm[k-1],a.perm[rng()%k]);
     }
     M f;y.walk(a,0,1,f);
     Val u{};
     for(auto &[q,c]:f)if(c){
       for(int j=0;j<need+3;++j)u[j]=mod(u[j]+1LL*c*t[2*j].sym(q[0]).tr()*t[2*j+1].sym(q[1]).tr());
       // Split two positions of the first symmetric row to the second.
       if(name=="a3111"||name=="a222"||name=="9511"){
         for(int i=0;i<10;++i)for(int k=0;k<i;++k){
           Block x{},y=q[1];
           y[4]=q[0][i];y[5]=q[0][k];
           sort(y.begin(),y.begin()+6);
           int r=0;
           for(int b=0;b<10;++b)if(b!=i&&b!=k)x[r++]=q[0][b];
           for(int j=0;j<need+3;++j)u[need+3+j]=mod(u[need+3+j]+1LL*c*t[2*j].sym(x).tr()*t[2*j+1].sym(y).tr());
         }
       }
     }
     for(int j=0;j<2*(need+3);++j)if(u[j]){
       if(piv[j][j]){
         int v=u[j];for(int k=j;k<2*(need+3);++k)u[k]=mod(u[k]-v*piv[j][k]);
       }else{
         int v=inv(u[j]);for(int k=j;k<2*(need+3);++k)piv[j][k]=mod(u[k]*v);
         list.push_back(a.str());count=0;break;
       }
     }
     if(replay)assert(count==0);
   }
   cerr<<name<<" "<<list.size()<<"/"<<need<<endl;
   cout<<name<<" "<<need;for(auto &s:list)cout<<" "<<s;cout<<endl;
 }
}
