// Evaluate the complete 15-row current Jacobian modulo a prime.
// Input gives the five cycle rows, eight tree responses and four loaded chains.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <random>
#include <vector>
using namespace std;
constexpr int P = 1000003;
int inv[P];
inline int red(int64_t a) { int r = a % P; return r < 0 ? r+P : r; }
inline int mul(int a, int b) { return red(int64_t(a)*b); }

template<int D>
using Block = array<array<int,D>,D>;
template<int D>
int det(Block<D> a) {
    int d=1;
    for(int j=0;j<D;j++){
        int i=j;
        while(i<D && !a[i][j]) ++i;
        if(i==D) return 0;
        if(i!=j) { swap(a[i],a[j]); d=-d; }
        d=mul(d,a[j][j]);
        int q=inv[a[j][j]];
        for(i=j+1;i<D;i++) if(a[i][j]){
            int w=mul(q,a[i][j]);
            for(int k=j+1;k<D;k++) a[i][k]=red(a[i][k]-int64_t(w)*a[j][k]);
        }
    }
    return d;
}
using Row=vector<int>;
int rank_of(vector<Row>& a) {
    int m=a.size(),n=a[0].size(),r=0;
    for(int j=0;j<n && r<m;j++){
        int i=r;
        while(i<m && !a[i][j]) ++i;
        if(i==m) continue;
        swap(a[r],a[i]);
        int q=inv[a[r][j]];
        for(i=r+1;i<m;i++) if(a[i][j]){
            int w=mul(q,a[i][j]);
            for(int k=j+1;k<n;k++) a[i][k]=red(a[i][k]-int64_t(w)*a[r][k]);
        }
        r++;
    }
    return r;
}
int C[5][12], F[8][12], H[4][3];

bool solution(mt19937& gen, int y[8][12]) {
    int t[12];
    for(int &v:t) v=gen()%(P-1)+1;
    // The five voltage equations for eight unit tree flows.
    int a[5][13]={};
    for(int i=0;i<5;i++) for(int j=0;j<13;j++){
        int v=0;
        for(int e=0;e<12;e++) v+=C[i][e]*t[e]*(j<5 ? C[j][e]:F[j-5][e]);
        a[i][j]=red(v);
    }
    for(int j=0;j<5;j++){
        int i=j;
        while(i<5 && !a[i][j]) ++i;
        if(i==5) return false;
        swap(a[i],a[j]);
        int q=inv[a[j][j]];
        for(int k=j;k<13;k++) a[j][k]=mul(a[j][k],q);
        for(i=0;i<5;i++) if(i!=j){
            int w=a[i][j];
            for(int k=j;k<13;k++) a[i][k]=red(a[i][k]-int64_t(w)*a[j][k]);
        }
    }
    for(int u=0;u<8;u++) for(int e=0;e<12;e++){
        int v=F[u][e];
        for(int i=0;i<5;i++) v-=a[i][5+u]*C[i][e];
        y[u][e]=red(v);
    }
    return true;
}

int main(){
    for(int i=2;i*i<=P;i++) if(P%i==0) return 1;
    inv[1]=1;
    for(int i=2;i<P;i++) inv[i]=P-mul(P/i,inv[P%i]);
    int id,bound;
    while(cin>>id>>bound){
        for(auto& c:C) for(int& z:c) cin>>z;
        for(auto& f:F) for(int& z:f) cin>>z;
        for(auto& h:H) for(int& z:h) cin>>z;
        if(!cin) return 2;
        mt19937 gen(405721+id);
        int d=bound+3;
        vector<array<int,4>> pts(d);
        for(auto& p:pts) for(int& v:p) v=gen()%P;
        vector<Row> out(d,Row(d));
        for(int u=0;u<d;u++){
            int y[8][12];
            while(!solution(gen,y)) {}
            // Pin derivative rows first. Ignore the common nonsingular
            // factors from the cycle metric and the four chain lengths.
            Block<15> m{};
            for(int j=0;j<4;j++) for(int l=0;l<5;l++) for(int i=0;i<3;i++)
                m[j][3*l+i]=red(C[l][H[j][0]]*((i==j)-(j==3)));
            for(int v=0;v<d;v++){
                for(int e=0;e<11;e++){
                    int w[4];
                    for(int j=0;j<4;j++){
                        int x=y[H[j][1]][e];
                        w[j]=red(x+int64_t(pts[v][j])*(y[H[j][2]][e]-x));
                    }
                    for(int i=0;i<3;i++) for(int l=0;l<5;l++)
                        m[4+e][3*l+i]=red(C[l][e]*(w[i]-w[3]));
                }
                out[u][v]=det<15>(m);
            }
        }
        int r=rank_of(out);
        cout<<id<<" "<<bound<<" "<<r<<endl;
    }
}
