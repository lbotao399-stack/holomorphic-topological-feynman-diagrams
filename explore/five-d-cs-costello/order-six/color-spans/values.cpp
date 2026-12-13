// Original rational density times sqrt(U) in a prime field. No integration.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>

namespace {
constexpr int prime = 1000000007;
struct F {
    int v;
    constexpr F(int x = 0) : v(x<0 ? x+prime : x) {}
    F operator+(F x) const { int t=v+x.v; return t>=prime ? t-prime : t; }
    F operator-(F x) const { return v-x.v; }
    F operator*(F x) const { return int(std::int64_t(v)*x.v%prime); }
    F &operator+=(F x) { return *this=*this+x; }
    F &operator-=(F x) { return *this=*this-x; }
    F inverse() const {
        assert(v);
        F a=*this,b=1;
        for(int i=prime-2;i;i>>=1,a=a*a) if(i&1) b=b*a;
        return b;
    }
};

using Row = std::array<F,19>;
using Forms = std::array<F,6>;
Row cycle[6], flow[3], response[3], t;
F inv[6][6], scale;
int pairs[15][2], matching[15][4], wedge[90][4];

int parity(int a,int b) {
    int k=0;
    for(int i=0;i<6;++i) if(a>>i&1) k+=__builtin_popcount(b&((1<<i)-1));
    return k%2 ? -1:1;
}

void prepare() {
    // Pfaffian pairings of six rows and ordered wedges of three two-forms.
    int mask[15],n=0;
    for(int i=0;i<6;++i) for(int j=i+1;j<6;++j) {
        pairs[n][0]=i;
        pairs[n][1]=j;
        mask[n++]=(1<<i)|(1<<j);
    }
    int m=0,w=0;
    for(int i=0;i<15;++i) for(int j=0;j<15;++j) if(!(mask[i]&mask[j]))
        for(int k=0;k<15;++k) if((mask[i]|mask[j]|mask[k])==63) {
            int sign=parity(mask[i],mask[j])*parity(mask[i]|mask[j],mask[k]);
            int term[4]={i,j,k,sign};
            std::copy_n(term,4,wedge[w++]);
            if(i<j && j<k) std::copy_n(term,4,matching[m++]);
        }
    assert(m==15 && w==90);
}

void solve() {
    F a[6][12]{};
    for(int i=0;i<6;++i) for(int j=0;j<6;++j) {
        for(int e=0;e<19;++e) a[i][j]+=cycle[i][e]*cycle[j][e]*t[e];
        a[i][6+j]=(i==j);
    }
    F U=1;
    for(int j=0;j<6;++j) {
        int p=j;
        while(p<6 && !a[p][j].v) ++p;
        assert(p<6);
        if(p!=j) { std::swap(a[p],a[j]); U=F(0)-U; }
        U=U*a[j][j];
        F z=a[j][j].inverse();
        for(int k=j;k<12;++k) a[j][k]=a[j][k]*z;
        for(int i=0;i<6;++i) if(i!=j) {
            F s=a[i][j];
            for(int k=j;k<12;++k) a[i][k]-=s*a[j][k];
        }
    }
    for(int i=0;i<6;++i) std::copy_n(a[i]+6,6,inv[i]);
    // Three occurrences of -1/2 in the Pfaffian. Omit differential 18.
    scale=(F(-8)*U*U*t[18]).inverse();
    for(int d=0;d<3;++d) {
        F b[6]{},v[6]{};
        for(int i=0;i<6;++i) for(int e=0;e<19;++e)
            b[i]+=cycle[i][e]*t[e]*flow[d][e];
        for(int i=0;i<6;++i) for(int j=0;j<6;++j) v[i]+=inv[i][j]*b[j];
        for(int e=0;e<19;++e) {
            response[d][e]=flow[d][e];
            for(int i=0;i<6;++i) response[d][e]-=cycle[i][e]*v[i];
        }
    }
}

F density(const int *perm) {
    constexpr int source[4][2]={{1,0},{0,1},{1,1},{-2,-2}};
    F hol[12][18];
    for(int a=0;a<2;++a) for(int e=0;e<18;++e) {
        F y=0;
        for(int d=0;d<3;++d) y+=response[d][e]*source[perm[d]][a];
        for(int i=0;i<6;++i) hol[6*a+i][e]=cycle[i][e]*y;
    }
    // Row reduction. In the remaining wedge, eliminate the pivot differentials.
    F factor=scale;
    int pivots[12],freecols[6],r=0,s=0;
    for(int e=0;e<18;++e) {
        int p=r;
        while(p<12 && !hol[p][e].v) ++p;
        if(p==12) {
            if(s==6) return 0;
            freecols[s++]=e;
            continue;
        }
        if(p!=r) { std::swap(hol[r],hol[p]); factor=F(0)-factor; }
        if(s&1) factor=F(0)-factor;
        factor=factor*hol[r][e];
        F z=hol[r][e].inverse();
        for(int j=e;j<18;++j) hol[r][j]=hol[r][j]*z;
        for(int i=0;i<12;++i) if(i!=r && hol[i][e].v) {
            F m=hol[i][e];
            for(int j=e;j<18;++j) hol[i][j]-=m*hol[r][j];
        }
        pivots[r++]=e;
    }
    assert(r==12 && s==6);
    Forms d[6][6]{},z[6][6]{};
    for(int i=0;i<6;++i) for(int j=i;j<6;++j) {
        for(int f=0;f<6;++f)
            d[i][j][f]=cycle[i][freecols[f]]*cycle[j][freecols[f]];
        for(int k=0;k<12;++k) {
            int e=pivots[k];
            F m=cycle[i][e]*cycle[j][e];
            if(m.v) for(int f=0;f<6;++f) d[i][j][f]-=m*hol[k][freecols[f]];
        }
        d[j][i]=d[i][j];
    }
    for(int i=0;i<6;++i) for(int j=0;j<6;++j)
        for(int k=0;k<6;++k) for(int f=0;f<6;++f) z[i][j][f]+=inv[i][k]*d[k][j][f];
    F a[15][15]{};
    for(int b=0;b<15;++b) for(int f=0;f<15;++f) {
        int i=pairs[b][0],j=pairs[b][1],x=pairs[f][0],y=pairs[f][1];
        for(int k=0;k<6;++k)
            a[b][f]+=d[i][k][x]*z[k][j][y]-d[i][k][y]*z[k][j][x];
    }
    F result=0;
    for(auto &m:matching) {
        F u=0;
        for(auto &w:wedge) {
            F x=a[m[0]][w[0]]*a[m[1]][w[1]]*a[m[2]][w[2]];
            if(w[3]>0) u+=x;
            else u-=x;
        }
        if(m[3]>0) result+=u;
        else result-=u;
    }
    return factor*result;
}
} // namespace

int main() {
    prepare();
    int perms[12][4],points,id;
    std::cin >> points;
    for(auto &slot:perms) for(auto &i:slot) std::cin >> i;
    while(std::cin >> id) {
        for(auto &r:cycle) for(auto &x:r) { int n; std::cin>>n; x=n; }
        for(auto &r:flow) for(auto &x:r) { int n; std::cin>>n; x=n; }
        for(int j=0;j<points;++j) {
            for(auto &x:t) std::cin >> x.v;
            assert(std::cin);
            solve();
            std::cout<<id<<' '<<j;
            for(auto &slot:perms) std::cout<<' '<<density(slot).v;
            std::cout<<'\n';
        }
    }
}
