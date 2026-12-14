// Exact ranks from the complement's connected components and source sums.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
using Triplet=std::array<int64_t,3>;
static Triplet cross(Triplet a,Triplet b){
 return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
static int rank(Triplet* v,int n){
 Triplet w={},t={},zero={};
 for(int j=0;j<n;j++){
  if(v[j]==zero)continue;
  if(w==zero)w=v[j];
  else if(t==zero)t=cross(w,v[j]);
  else if(t[0]*v[j][0]+t[1]*v[j][1]+t[2]*v[j][2])return 3;
 }
 return (w!=zero)+(t!=zero);
}
extern "C" void get_dimensions(int* edges,int* source,int* masks,int n,int* results){
 for(int m=0;m<n;m++){
  int label[12];
  for(int k=0;k<12;k++)label[k]=k;
  int c=12;
  for(int j=0;j<16;j++){
   if(masks[m]>>j&1)continue;
   int a=label[edges[2*j]],b=label[edges[2*j+1]];
   if(a==b)continue;
   c--;
   for(auto& z:label)if(z==a)z=b;
  }
  Triplet v[12]={};
  for(int i=0;i<12;i++)for(int j=0;j<3;j++)v[label[i]][j]+=source[3*i+j];
  results[m]=10*(8-c)+rank(v,12);
 }
}

// Span of maximal minors as forms in three charge coordinates.
constexpr int64_t prime=2147483647;
static int det(int m,int mask,int* v,int* row){
 if(!m)return 1;
 int64_t total=0;
 int s=1;
 for(int k=mask;k;k&=k-1){
  int j=__builtin_ctz(k);
  int64_t x=v[4*row[m-1]+j];
  total=(total+s*x*det(m-1,mask^(1<<j),v,row))%prime;
  s=-s;
 }
 return int((total+prime)%prime);
}
extern "C" void span(int d,int* entries,int* masks,int n,int* output){
 // Values for all subsets of d rows, indexed by the row mask.
 assert(1<=d&&d<=4);
 int D=(d+1)*(d+2)/2, nodes[15][16*4]={};
 int k=0;
 for(int a=0;a<=d;a++)for(int b=0;b+a<=d;b++,k++){
  for(int i=0;i<16;i++)for(int j=0;j<d;j++){
   int* u=entries+3*d*i+j;
   nodes[k][4*i+j]=(u[0]+int64_t(a)*u[d]+int64_t(b)*u[2*d])%prime;
  }
 }
 static int cache[65536][15];
 bool seen[65536]={};
 for(int i=0;i<n;i++){
  int basis[15][15]={},r=0;
  int T=masks[i];
  for(int M=T;M&&r<D;M=(M-1)&T){
   if(__builtin_popcount(M)!=d)continue;
   if(!seen[M]){
    int rows[4]={},j=0;
    for(int x=M;x;x&=x-1)rows[j++]=__builtin_ctz(x);
    for(int a=0;a<D;a++)cache[M][a]=det(d,(1<<d)-1,nodes[a],rows);
    seen[M]=true;
   }
   int64_t A[15];
   for(int j=0;j<D;j++)A[j]=cache[M][j];
   for(int j=0;j<D;j++){
    if(!A[j])continue;
    if(!basis[j][j]){
     for(int a=j;a<D;a++)basis[j][a]=A[a];
     r++;
     break;
    }
    for(int a=D-1;a>j;a--)A[a]=(A[a]*basis[j][j]-A[j]*basis[j][a])%prime;
   }
  }
  output[i]=r;
 }
}
