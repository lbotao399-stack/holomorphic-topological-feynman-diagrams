// Generic tangent tests for leading normal Ward symbols.
#include <algorithm>
#include <cstdlib>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>
using R = std::vector<int>;
using M = std::vector<R>;
constexpr int p = 127;
int mod(int x){ return (x%p+p)%p; }
int inv(int x){
    assert(mod(x));
    for(int i=1;i<p;i++) if(mod(i*x)==1) return i;
    std::abort();
}
uint32_t seed=173;
int draw(){ seed=1664525u*seed+1013904223u; return (seed>>8)%p; }
M nullspace(M a){
    const int m=a.size(),n=a[0].size();
    R pivots,free;
    for(int j=0;j<n;j++){
        int k=pivots.size(),t=k;
        while(t<m&&!a[t][j]) t++;
        if(t==m){free.push_back(j);continue;}
        std::swap(a[k],a[t]);
        int c=inv(a[k][j]);
        for(int i=0;i<n;i++) a[k][i]=mod(a[k][i]*c);
        for(int r=0;r<m;r++) if(r!=k&&a[r][j]){
            c=a[r][j];
            for(int i=0;i<n;i++) a[r][i]=mod(a[r][i]-c*a[k][i]);
        }
        pivots.push_back(j);
    }
    M b;
    for(int x:free){
        R v(n); v[x]=1;
        for(int i=0;i<int(pivots.size());i++) v[pivots[i]]=mod(-a[i][x]);
        b.push_back(v);
    }
    return b;
}
struct Rank {
    int dim,rank=0,det=1;
    std::vector<std::vector<uint16_t>> basis;
    explicit Rank(int n):dim(n),basis(n){}
    void add(std::vector<uint16_t> v){
        assert(int(v.size())==dim);
        for(int j=0;j<dim;j++) if(v[j]){
            if(basis[j].empty()){
                int c=inv(v[j]);det=mod(det*v[j]);
                for(int i=0;i<j;i++) if(basis[i].empty()) det=mod(-det);
                for(int i=j;i<dim;i++) v[i]=mod(v[i]*c);
                basis[j]=std::move(v);
                rank++; return;
            }
            uint16_t c=p-v[j];
            const auto &u=basis[j];
            for(int i=j;i<dim;i++)
                v[i]=static_cast<uint16_t>(v[i]+c*u[i])%p;
        }
    }
};
void test(int n,int d){
    // ker q_i is represented by three coordinates. Last coordinate is eliminated.
    M q(n,R(4));
    for(int i=0;i<n-1;i++){
        do {for(int &x:q[i]) x=draw();} while(!q[i][3]);
        for(int j=0;j<4;j++) q[n-1][j]=mod(q[n-1][j]-q[i][j]);
    }
    assert(q[n-1][3]);
    M W(4,R(3*n));
    for(int i=0;i<n;i++) for(int j=0;j<3;j++){
        W[j][3*i+j]=1;
        W[3][3*i+j]=mod(-q[i][j]*inv(q[i][3]));
    }
    // Select a basis of dual K by appending rows to the four constraints.
    M B;
    for(int s=0;s<4;s++) for(int t=s+1;t<4;t++){
        R b(3*n);
        for(int i=0;i<n;i++){
            b[3*i+s]=q[i][t];
            if(t<3) b[3*i+t]=mod(-q[i][s]);
        }
        for(auto& w:W) assert(mod(std::inner_product(w.begin(),w.end(),b.begin(),0))==0);
        B.push_back(b);
    }
    M H=nullspace(B);
    assert(int(H.size())==3*n-6);
    M rows=W;
    for(auto &v:H){
        rows.push_back(v);
        if(int(nullspace(rows).size())!=3*n-int(rows.size())) rows.pop_back();
    }
    M T(rows.begin()+4,rows.end());
    const int D=3*n-10;
    assert(int(T.size())==D);
    int N=D*(D-1)/2;
    if(d==3) N=N*(D-2)/3;
    Rank A(N);
    int samples=0;
    for(int itr=0;itr<N+64&&A.rank<N;itr++){
        // Distinct positions carrying tangent vectors. Find all their linear relations.
        int r=4+d;
        R slots(n); std::iota(slots.begin(),slots.end(),0);
        M u(4,R(r)),project(D,R(r));
        for(int i=0;i<r;i++){
            std::swap(slots[i],slots[i+draw()%(n-i)]);
            int j=3*slots[i];
            for(int k=0;k<3;k++){
                int a=draw();
                for(int t=0;t<4;t++) u[t][i]=mod(u[t][i]+a*W[t][j+k]);
                for(int t=0;t<D;t++) project[t][i]=mod(project[t][i]+a*T[t][j+k]);
            }
        }
        M K=nullspace(u);
        if(int(K.size())!=d) continue;
        M z(d,R(D));
        for(int i=0;i<d;i++) for(int j=0;j<D;j++)
            z[i][j]=mod(std::inner_product(K[i].begin(),K[i].end(),project[j].begin(),0));
        std::vector<uint16_t> x;
        for(int i=0;i<D;i++) for(int j=i+1;j<D;j++){
            int a=z[0][i]*z[1][j]-z[1][i]*z[0][j];
            if(d==2){x.push_back(mod(a));continue;}
            int b=z[1][i]*z[2][j]-z[2][i]*z[1][j];
            int c=z[2][i]*z[0][j]-z[0][i]*z[2][j];
            for(int k=j+1;k<D;k++) x.push_back(mod(a*z[2][k]+b*z[0][k]+c*z[1][k]));
        }
        A.add(std::move(x)); samples++;
    }
    assert(A.rank==N && samples==N && A.det);
    std::cout<<"arity "<<n<<" exterior "<<d<<" columns "<<N<<" samples "<<samples
             <<" rank "<<A.rank<<" determinant of pivot rows mod "<<p<<" = "<<A.det<<std::endl;
}
int main(){
    test(11,2);
    test(12,3);
}
