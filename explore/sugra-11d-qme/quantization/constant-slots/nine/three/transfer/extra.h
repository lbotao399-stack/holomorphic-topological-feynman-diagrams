#include <fstream>
#include <string>
#include <cstdint>
// Each flag monomial has the two simple lowering degrees i+j,j+k.
struct Shift { int p,b,c,d,bd; };
struct Chart {
  int size,indices[512]{};
  vector<Shift> moves;
  int idx(int i,int j,int k)const{
    if(min({i,j,k})<0)return 0;
    int v=indices[64*i+8*j+k];assert(v>0);return v;
  }
  void init(int m,int n){
    assert(m<=7 && n<=7);
    size=0;
    for(int j=0;j<=min(m,n);j++)
      for(int i=0;i+j<=m;i++)
        for(int k=0;k+j<=n;k++){
          indices[64*i+8*j+k]=++size;
          moves.push_back({size,idx(i-1,j,k),idx(i,j-1,k),idx(i,j,k-1),idx(i-1,j,k-1)});
        }
    assert(size<224);
  }
};
struct Poly { int a,b,c,d,bd;};
using Mat=array<Poly,176>;
void forms(Mat& F, const Frame&p,const Frame&u,int n){
  for(int i=0;i<n;i++){
    F[1<<i]={p[i][0],p[i][1],p[i][2],0,0};
    F[64+(1<<i)]={u[i][2],0,-u[i][0],u[i][1],-u[i][0]};
    for(int j=0;j<i;j++){
      auto det=[&](const Frame& X,int a,int b){return md(X[j][a]*X[i][b]-X[j][b]*X[i][a]);};
      int mask=(1<<i)+(1<<j);
      int s=det(p,1,2);
      F[mask]={det(p,0,1),0,-s,-det(p,0,2),-s};
      F[64+mask]={det(u,2,1),-det(u,2,0),-det(u,0,1),0,0};
    }
  }
}
struct Head{
  vector<int> factors;
  struct Term{Col checks; Row coeff;};
  vector<Term> tails;
};
struct Piece{
  vector<Head> heads;
  vector<W> perms;
};
struct Ext{
  struct Factor {int i,x,y,z,l,m;};
  int start,K,g,order;
  Chart chart;
  vector<vector<Factor>> groups;
  map<W,Piece> parts;
  void read(int n,int h,int at){
    string fn;int r,t;
    cin>>fn>>order>>g>>r>>t;
    chart.init(r,t);
    start=at;
    ifstream is(fn);
    int np; is>>K>>np;
    assert(is&&K>0&&np>0);
    groups.resize(g);
    for(auto&G:groups){
      int D;cin>>D;
      for(int j=0;j<D;j++){
        int ib,ic,id;Factor f;
        cin>>ib>>ic>>id>>f.x>>f.y>>f.z>>f.l>>f.m;
        f.i=chart.idx(ib,ic,id);
        G.push_back(f);
      }
    }
    for(int v=0;v<np;v++){
      W key{};
      for(int j=0;j<n;j++)is>>key[j];
      Piece&A=parts[key];
      W perm{0,1,2,3,4,5,6};
      do{
        bool ok=true;
        for(int i=0;i<h;i++) if(key[perm[i]]!=key[i])ok=false;
        if(ok)A.perms.push_back(perm);
      }while(next_permutation(perm.begin(),perm.begin()+h));
      map<Col,int> pos;
      int D;is>>D;
      for(int i=0;i<D;i++){
        Row vec(K);for(auto&x:vec)is>>x;
        int size;is>>size;
        Col checks,ls;
        for(int l=0;l<size;l++){
          int x;is>>x;
          if(x<128&&__builtin_popcount(x&63)<3)ls.push_back(x);
          else checks.push_back(x);
        }
        if(!pos.count(ls)){
          pos[ls]=A.heads.size();
          A.heads.push_back({ls,{}});
        }
        A.heads[pos[ls]].tails.push_back({checks,vec});
      }
      assert(is);
    }
  }
  void evaluate(const Wave&w,const W&ords,int n,int h,Row&out){
    for(int e=0;e<=h;e++) if(ords[e]==order){
      W key{};for(int i=0;i<n;i++) key[i]=ords[i+(i>=e)];
      auto it=parts.find(key);
      if(it==parts.end())continue;
      auto&A=it->second;
      vector<Row> weights(g,Row(chart.size+1));
      for(int j=0;j<g;j++) for(auto&u:groups[j]){
        int v=w.u[e][u.l]*u.m%P;
        for(int l=0;l<u.x;l++)v=v*w.p[e][0]%P;
        for(int l=0;l<u.y;l++)v=v*w.p[e][1]%P;
        for(int l=0;l<u.z;l++)v=v*w.p[e][2]%P;
        weights[j][u.i]=(weights[j][u.i]+v)%P;
      }
      for(auto&perm:A.perms){
        Frame p{},u{};
        for(int i=0;i<n;i++){int j=perm[i]+(perm[i]>=e);p[i]=w.p[j];u[i]=w.u[j];}
        int s=(e%2?1:-1)*sign(perm,n);
        Func f;f.fill(f.a,p,u,n);
        Mat mat;forms(mat,p,u,n);
        for(auto&Hd:A.heads){
          int raw[2][224]={{0,1},{0}};
          int cur=0;
          for(int v:Hd.factors){
            auto T=mat[v];
            auto src=raw[cur],dst=raw[cur^1];
            for(auto&d:chart.moves)dst[d.p]=(T.a*src[d.p]+T.b*src[d.b]+T.c*src[d.c]+T.d*src[d.d]+T.bd*src[d.bd])%P;
            cur^=1;
          }
          int64_t cf[2048];assert(K<=2048); fill(cf,cf+K,0);
          for(auto&z:Hd.tails){
            int a=f.evaluate(z.checks);
            for(int k=0;k<K;k++)cf[k]+=a*z.coeff[k];
          }
          for(int j=0;j<g;j++){
            int q=0;
            for(int t=1;t<=chart.size;t++)q+=raw[cur][t]*weights[j][t];
            q=q%P*s;
            for(int k=0;k<K;k++){
              auto&v=out[start+k*g+j];
              v=(v+(cf[k]%P)*q)%P;
            }
          }
        }
      }
    }
  }
};
void storecycles(vector<Slot>&slots,Elim&el,int d,int size,string file){
  if(size<0)return;
  int rank=0;
  for(int i=0;i<d;i++)rank+=!el.arr[i].empty();
  assert(d>=rank+size);
  vector<Row> basis(size+el.d-d,Row(d));int ix=-1;
  for(auto&z:basis){++ix;
    for(int i=d-1;i>=0;i--){
      auto&A=el.arr[i];
      if(A.empty())z[i]=ix<size?gen()%P:0;
      else{
        int64_t c=ix<size||d+ix-size>=el.end[i]?0:A[d+ix-size-i];
        for(int j=i+1;j<d&&j<el.end[i];j++) c+=int64_t(A[j-i])*z[j];
        z[i]=md(-int(c%P));
      }
    }
  }
  ofstream os(file);
  os<<basis.size()<<" "<<slots.size()<<"\n";
  for(auto&S:slots){
    for(int i=0;i<S.n;i++)os<<S.orders[i]<<" ";
    os<<S.d<<"\n";
    for(int j=0;j<S.d;j++){
      for(auto&z:basis)os<<z[S.off+j]<<" ";
      auto&L=S.cols[j];
      os<<L.size();for(int z:L)os<<" "<<z;os<<"\n";
    }
  }
  assert(os);
}
