#define EXACT_INTEGER
#define SUGRA_PHYSICAL_WORDS_ONLY
#include "../../../../collaboration/five_theta/check_physical.cpp"
#include <gmpxx.h>
#include <numeric>
#include <tuple>
#include <climits>
#include <cassert>
using namespace std;
using LL=long long;
using I=__int128_t;

// Sparse polynomial in the four initial-current coordinates.
// Each monomial has total degree at most 8 after factoring the nine forms.
struct Poly{
 vector<pair<int,LL>> v;
};
constexpr int order=8,D=9,N=D*D*D*D;
constexpr int unit[4]={1,D,D*D,D*D*D};
LL coeff[N];
int idx[N],len=0;
bool seen[N];
void mon(int k,LL c){
 assert(k>=0&&k<N);
 if(!seen[k]){seen[k]=true;idx[len++]=k;}
 coeff[k]+=c;
}
void add(const Poly&h,LL w=1){for(auto [i,v]:h.v)mon(i,w*v);}
void mul(const Poly&a,const Poly&b,LL w=1){
 for(auto [i,u]:a.v)for(auto [j,v]:b.v)mon(i+j,w*u*v);
}
Poly finish(){
 Poly z;
 for(int i=0;i<len;i++){int k=idx[i];if(coeff[k])z.v.emplace_back(k,coeff[k]);coeff[k]=0;seen[k]=false;}
 len=0;return z;
}
Poly one(int v){if(v)mon(0,v);return finish();}
using PM=array<Poly,25>;
using PT=array<Poly,125>;
using Vec=array<Poly,5>;
using Pt=array<int,2>;
array<Pt,4> hard={Pt{1,0},Pt{0,1},Pt{2,3},Pt{-3,-4}};
array<int,10> path;
array<int,10> labels;
array<int,3> shape;
array<Pt,3> delta;
array<Pt,10> before;
Poly linear(int P,int j,int c){
 mon(0,c);
 if(P==2){mon(unit[j],-1);mon(unit[j+2],-1);}
 else mon(unit[2*P+j],1);
 return finish();
}
// Evaluate each literal Wick vertex in the polynomial ring.
// Endpoints have labels -1 and no external polarization.
PT local(const Vertex&t,int slot,int label){
 bool end=slot==0||slot==11;
 array<Vec,14> y;
 if(end){
  for(int P=0;P<3;P++){
   int e=slot?edgeids[P].back():edgeids[P].front();
   for(int h=0;h<2;h++){
    auto l=linear(P,h,slot?delta[P][h]:0);add(l,slot?1:-1);y[e][h]=finish();
   }
  }
 }else{
  int i=slot-1,P=path[i];
  int e=i+P;
  for(int h=0;h<2;h++){
    int d=label<4?hard[label][h]:0;
    y[e][h]=linear(P,h,before[i][h]);
    add(y[e][h],-1);mon(0,-d);y[e+1][h]=finish();
    y[13][h]=one(d);
  }
  if(label>=4){y[13][label-2]=one(1);y[e+1][label-2]=one(-1);}
 }
 PT a;
 int pol=end?-1:label==0?1:label<4?1+label:2+(label-3)%3;
 int sign=label==0?-1:1;
 for(auto w:t.words){
  if(w.external_axis!=pol)continue;
  if(label>=4){
   // Linear term in this slot's transverse momentum.
   int count=(w.first_axis>=2)+(w.second_slot>=0&&w.second_axis>=2);
   if(count!=1)continue;
  }
  const auto&b=y[w.first_slot][w.first_axis];
  if(b.v.empty())continue;
  if(w.second_slot<0)add(b,sign*w.scale);
  else mul(b,y[w.second_slot][w.second_axis],sign*w.scale);
  add(a[w.element]);a[w.element]=finish();
 }
 if(t.cubic)for(auto &p:a)for(auto &[i,v]:p.v){assert(v%6==0);v/=6;}
 return a;
}
PM matrix(const PM&a,const PM&b){
 PM v;
 for(int i=0;i<5;i++)for(int j=0;j<5;j++){
   for(int k=0;k<5;k++)mul(a[i*5+k],b[k*5+j]);
   v[i*5+j]=finish();
 }
 return v;
}
// Antisymmetrize over the transverse labels on one path at a time.
struct Block{
 PT left,right;
 array<array<PM,3>,10> T;
 array<vector<pair<array<int,10>,PM>>,3> chains;
 Block(const Flow&f){
  left=local(*f.local[0],0,-1);
  right=local(*f.local[11],11,-1);
  for(int i=0;i<10;i++)for(int c=0;c<(labels[i]==4?3:1);c++){
   auto z=local(*f.local[i+1],i+1,labels[i]+c);
   for(int j=0;j<25;j++)T[i][c][j]=move(z[j]);
  }
  for(int P=0;P<3;P++){
   vector<int> pos;
   for(int i=0;i<10;i++)if(labels[i]==4&&path[i]==P)pos.push_back(i);
   int n=pos.size();
   for(int mask=0;mask<8;mask++)if(__builtin_popcount(mask)==n){
    vector<int> u;for(int j=0;j<3;j++)if(mask>>j&1)u.push_back(j);
    array<int,10> order=labels;
    for(int j=0;j<n;j++)order[pos[j]]+=u[j];
    vector<pair<PM,int>> list;
    do{
     auto t=labels;for(int j=0;j<n;j++)t[pos[j]]+=u[j];
     PM A;
     for(int j=0;j<5;j++)A[j*5+j]=one(1);
     for(int v:vertices[P])A=matrix(A,T[v-1][t[v-1]-labels[v-1]]);
     list.emplace_back(move(A),signature(u));
    }while(next_permutation(u.begin(),u.end()));
    PM B;
    for(int a=0;a<25;a++){
     for(auto&[v,s]:list)add(v[a],s);
     B[a]=finish();
    }
    chains[P].emplace_back(order,move(B));
   }
  }
 }
 Poly run(){
  vector<pair<int,Poly>> lf,rt;
  for(int i=0;i<125;i++){
   if(!left[i].v.empty())lf.emplace_back(i,left[i]);
   if(!right[i].v.empty())rt.emplace_back(i,right[i]);
  }
  vector<Poly> result;
  for(auto&[a,A]:chains[0])for(auto&[b,B]:chains[1])for(auto&[c,C]:chains[2]){
   array<int,10> q;int counts[3]={};
   for(int i=0;i<10;i++){
    q[i]=path[i]==0?a[i]:path[i]==1?b[i]:c[i];
    if(q[i]>=4)counts[q[i]-4]++;
   }
   if(counts[0]!=2||counts[1]!=2||counts[2]!=2)continue;
   int s=signature(q);
   for(auto&[i,L]:lf)for(auto&[j,R]:rt){
     auto&x=A[(i/25)*5+j/25];auto&y=B[(i/5%5)*5+j/5%5];auto&z=C[(i%5)*5+j%5];
     if(x.v.empty()||y.v.empty()||z.v.empty())continue;
     mul(L,x,s);auto p=finish();mul(p,y);p=finish();
     mul(z,R);auto q=finish();mul(p,q);result.push_back(finish());
   }
  }
  for(auto&v:result)add(v);return finish();
 }
};
// The minus sign includes moving to paired transverse rows.
int determinant(){
 array<array<int,4>,4> a{};
 for(int i=0;i<10;i++)if(labels[i]<4){
  int j=labels[i];
  for(int l=0;l<2;l++){
   if(path[i]!=2)a[j][l]=hard[j][l];
   if(path[i]!=0)a[j][l+2]=hard[j][l];
  }
 }
 array<int,4> p={0,1,2,3};int d=0;
 do{
  int h=signature(p);for(int i=0;i<4;i++)h*=a[i][p[i]];
  d+=h;
 }while(next_permutation(p.begin(),p.end()));
 return -d;
}
long long choose[10][10],fac[10],rising[3][10],angular[10],denpath;
array<vector<pair<array<int,6>,LL>>,N> expansion;
LL ang[3][10];
array<int,4> exponents(int k){
 array<int,4> a;for(int i=0;i<4;i++){a[i]=k%9;k/=9;}return a;
}
// Expand each monomial of (ell_A, ell_B) in the three weighted path
// means. Use one common denominator for the exact conductance moments.
void prepare(){
 fac[0]=1;angular[0]=1;
 for(int i=0;i<=8;i++){
  for(int j=0;j<=i;j++)choose[i][j]=j&&j<i?choose[i-1][j-1]+choose[i-1][j]:1;
  if(i){fac[i]=fac[i-1]*i;angular[i]=angular[i-1]*(11+2*i);}
 }
 for(int p=0;p<3;p++){
  rising[p][0]=ang[p][0]=1;
  for(int i=1;i<=8;i++){
   rising[p][i]=rising[p][i-1]*(shape[p]+i-1);
   ang[p][i]=ang[p][i-1]*(11-2*shape[p]+2*i);
  }
 }
 denpath=1;
 for(int i=0;i<=8;i++)for(int j=0;j<=8-i;j++)denpath=lcm(denpath,rising[0][i]*rising[1][j]*rising[2][8-i-j]);
 for(int k=0;k<N;k++){
  auto e=exponents(k);int degree=accumulate(e.begin(),e.end(),0);
  if(degree>8)continue;
  map<array<int,6>,LL> terms;
  for(int i=0;i<=e[0];i++)for(int j=0;j<=e[1];j++)for(int l=0;l<=e[2];l++)for(int m=0;m<=e[3];m++){
    int u=i+l,v=j+m;
    LL z=choose[e[0]][i]*choose[e[1]][j]*choose[e[2]][l]*choose[e[3]][m];
    if((degree-u-v)%2)z=-z;
    z*=ang[0][i+j]*ang[1][l+m]*(angular[8]/angular[u+v]);
    for(int a=0;a<=u;a++)for(int b=0;b<=u-a;b++)for(int c=0;c<=v;c++)for(int d=0;d<=v-c;d++){
     array<int,6> g{e[0]-i+a,e[1]-j+c,e[2]-l+b,e[3]-m+d,u-a-b,v-c-d};
     terms[g]+=z*choose[u][a]*choose[u-a][b]*choose[v][c]*choose[v-c][d];
    }
  }
  for(auto&[g,z]:terms)if(z)expansion[k].emplace_back(g,z);
 }
}
mpz_class convert(I x){
 bool sign=x<0;if(sign)x=-x;
 mpz_class y;
 mpz_import(y.get_mpz_t(),1,1,sizeof(x),0,0,&x);
 return sign?-y:y;
}
// Generate resistance moments with three bivariate generating series.
mpz_class integrate(const Poly&r){
 LL H[3][9][9]={};
 for(int P=0;P<3;P++){
   H[P][0][0]=1;
   for(int v:vertices[P]){
    auto d=before[v-1];int a=labels[v-1];
    if(a<4)for(int k=0;k<2;k++)d[k]+=hard[a][k];
    for(int x=0;x<=8;x++)for(int y=0;y<=8-x;y++){
     if(x)H[P][x][y]+=d[0]*H[P][x-1][y];
     if(y)H[P][x][y]+=d[1]*H[P][x][y-1];
    }
   }
   for(int x=0;x<=8;x++)for(int y=0;y<=8-x;y++)H[P][x][y]*=fac[x]*fac[y];
 }
 mpz_class result=0;
 for(auto [k,coef]:r.v){
  assert(!expansion[k].empty());
  I z=0;
  for(auto [g,a]:expansion[k]){
    LL n=1,d=1;
    for(int p=0;p<3;p++){
      int x=g[2*p],y=g[2*p+1];
      n*=H[p][x][y];d*=rising[p][x+y];
    }
    assert(denpath%d==0);
    z+=(I)a*n*(denpath/d);
  }
  result+=convert(z)*long(coef);
 }
 return result;
}
// Raw comparison on all 90 transverse words for selected placements.
// Keep every transverse current and balance the complete ten momenta.
int det10(array<array<int,10>,10> m){
 int sign=1,last=1;
 for(int i=0;i<9;i++){
  int j=i;
  while(j<10&&!m[j][i])j++;
  if(j==10)return 0;
  if(j!=i){swap(m[i],m[j]);sign=-sign;}
  for(int k=i+1;k<10;k++)for(int h=i+1;h<10;h++){
   int z=m[k][h]*m[i][i]-m[k][i]*m[i][h];
   assert(z%last==0);m[k][h]=z/last;
  }
  last=m[i][i];
 }
 return sign*m[9][9];
}
int control(const Poly&poly,int det,const vector<Flow>&flow,int index){
 V A{1+index,-2,1,2,-1},B{-3,2+index,2,-1,1},C{};
 for(int j=0;j<5;j++)C[j]=-A[j]-B[j];
 array<int,4> t{A[0],A[1],B[0],B[1]};
 LL projected=0;
 for(auto [k,v]:poly.v){
  auto ex=exponents(k);
  for(int j=0;j<4;j++)for(int i=0;i<ex[j];i++)v*=t[j];
  projected+=v;
 }
 array<int,6> soft{4,4,5,5,6,6};
 LL direct=0;
 int checked=0;
 do{
  array<array<int,10>,10> M{};
  array<V,12> p{};
  array<int,12> pol{};
  int used=0;
  for(int i=0;i<10;i++){
   int h=labels[i]==4?soft[used++]:labels[i];
   V &q=p[i+1];
   if(h==0){q[0]=1;pol[i+1]=1;}
   if(h==1){q[1]=1;pol[i+1]=2;}
   if(h==2){q[0]=hard[2][0];q[1]=hard[2][1];pol[i+1]=3;}
   if(h==3){q={hard[3][0],hard[3][1],-2,-2,-2};pol[i+1]=4;}
   if(h>=4){q[h-2]=1;pol[i+1]=2+(h-3)%3;}
   for(int j=0;j<5;j++){
    if(path[i]!=2)M[i][j]=q[j];
    if(path[i]!=0)M[i][5+j]=q[j];
   }
  }
  array<V,13> Y{};
  for(int h=0;h<3;h++){
   V y=h==0?A:h==1?B:C;
   for(int e:edgeids[h]){
    Y[e]=y;
    for(int j=0;j<5;j++)y[j]+=p[::ends[e][1]][j];
   }
  }
  int d=det10(M);
  // raw_numerator uses +e_1 instead of -e_1 for the first wave.
  direct-=d*raw_numerator(flow,Y,pol,p);
  checked++;
 }while(next_permutation(soft.begin(),soft.end()));
 assert(checked==90&&projected*det==direct);
 return direct!=0;
}

int main(int argc,char**argv){
 assert(argc==3&&string(argv[1]).size()==3);
 int y=atoi(argv[2]);assert(y==3||y==4);
 hard[2][1]=y;hard[3][1]=-y-1;
 for(int i=0;i<3;i++)shape[i]=argv[1][i]-'0';
 assert(accumulate(shape.begin(),shape.end(),0)==13);
 for(int i:shape)assert(i>=1&&i<=6);
 topology(shape);
 for(int i=0;i<3;i++)for(int j:vertices[i])path[j-1]=i;
 FlowPlans flows(9);
 prepare();
 labels={0,1,2,3,4,4,4,4,4,4};
 int count=0,live=0,controls=0,verified=0;
 mpz_class sum=0;
 do{
  int d=determinant();
  if(!d)continue;
  delta={};int slot=-1;
  for(int i=0;i<10;i++){
   int h=labels[i];before[i]=delta[path[i]];
   if(h<4)for(int j=0;j<2;j++)delta[path[i]][j]+=hard[h][j];
   if(h==0)slot=i;
  }
  vector<Poly> f;
  for(auto&flow:flows.by_sites[1023^(1<<slot)])f.push_back(Block(flow).run());
  int j=0;for(auto&flow:flows.by_sites[1023^(1<<slot)])add(f[j++],flow.wick);
  auto z=finish();
  if(count%487==1){
   verified+=control(z,d,flows.by_sites[1023^(1<<slot)],controls%3);
   controls++;
  }
  count++;
  if(!z.v.empty()){
    live++;
    sum+=integrate(z)*(8*d);
  }

 }while(next_permutation(labels.begin(),labels.end()));
 mpq_class val(sum,convert((I)denpath*angular[8]));val.canonicalize();
 cout<<argv[1]<<" "<<y<<" "<<count<<" "<<live<<" "<<controls<<" "<<verified<<" "<<val<<endl;
 return 0;
}
