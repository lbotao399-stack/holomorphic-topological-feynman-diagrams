// Evaluate in original test order. Each term chooses which generators hit a slot.
// All exterior signs are counted directly from preceding odd arguments.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <vector>
using namespace std;
using Vec = array<int,5>;
using Wave = pair<Vec, Vec>;
using Row = array<int,9>;
using Big = long long;
using Expansion = vector<pair<int,Big>>;
const Vec zero{};
Vec unit(int i) {Vec x{}; x[abs(i)-1] = i>0?1:-1; return x;}
int sign(int n){return n%2?-1:1;}
Vec combine(int a, Vec u, int b, Vec v) {
    for(int i=0;i<5;++i)u[i]=a*u[i]+b*v[i];
    return u;
}
int dot(Vec u, Vec v) {
    int x=0; for(int i=0;i<5;++i)x+=u[i]*v[i]; return x;
}
int minor(Vec a, Vec b, Vec c, Vec d, Vec e) {
    int f[32]={1};
    for(Vec v:{a,b,c,d,e}) {
        for(int i=31;i>=0;--i){
            if(!f[i])continue;
            for(int j=0;j<5;++j)if(!(i>>j&1))
                f[i|(1<<j)]+=f[i]*v[j]*sign(__builtin_popcount(i>>(j+1)));
            f[i]=0;
        }
    }
    return f[31];
}
Vec dual(Vec a, Vec b, Vec c, Vec d) {
    Vec x{};
    for(int j=0;j<5;++j)x[j]=minor(a,b,c,d,unit(j+1));
    return x;
}
signed char crossing[1024][1024];
void init() {
    for(int m=0;m<1024;++m)for(int n=0;n<1024;++n)if(!(m&n)){
        int z=0;
        // An operator on the later slot crosses every earlier generator
        // that has already acted on the preceding slots.
        for(int i=0;i<10;++i)if(m>>i&1)z+=__builtin_popcount(n>>(i+1));
        crossing[m][n]=sign(z);
    }
}
struct Choices {
    vector<pair<int,Vec>> list[2];
    void advance(int index, int start, int mask, Wave x) {
        bool odd=(index!=8)^(__builtin_parity(mask)!=0);
        // Initial parity of the preceding unconverted slots.
        list[odd].push_back({mask,combine(sign(index*__builtin_parity(mask)),x.second,0,zero)});
        int t=0;
        for(int i=0;i<5;++i)for(int j=i+1;j<5;++j,++t){
            if(t<start)continue;
            auto l=unit(i+1), r=unit(j+1);
            auto y=odd?combine(x.second[j],l,-x.second[i],r):dual(l,r,x.first,x.second);
            if(y!=zero)advance(index,t+1,mask|(1<<t),{x.first,y});
        }
    }
    Expansion at(bool odd,Vec coefficient)const{
        Expansion v;
        for(auto& [m,x]:list[odd]){
            int a=dot(x,coefficient);
            if(a)v.push_back({m,a});
        }
        return v;
    }
};
Big top(const array<const Expansion*,9>& factors) {
    for(auto f:factors)if(f->empty())return 0;
    Expansion v=*factors[0];
    for(int i=1;i<8;++i){
        Expansion out;
        for(auto [k,x]:v)for(auto [j,y]:*factors[i]){
            if(int z=crossing[k][j])out.push_back({k|j,z*x*y});
        }
        if(out.empty())return 0;
        // Merge only occupied entries.
        if(out.size()>48){
            Big a[1024]={};
            for(auto [m,x]:out)a[m]+=x;
            v.clear();
            for(auto [m,x]:out)if(a[m]){v.push_back({m,a[m]});a[m]=0;}
        } else v=move(out);
    }
    Big ans=0;
    for(auto [m,x]:v)for(auto [n,y]:*factors[8])
        if((m^n)==1023)ans+=crossing[m][n]*x*y;
    return ans;
}
Vec minors[9][9][9][9];
array<Big,3> response(const array<Wave,9>& test) {
    Vec p[9];
    Choices opts[9];
    Expansion xx[9][9], ff[9][5];
    for(int i=0;i<9;++i){p[i]=test[i].first;opts[i].advance(i,0,0,test[i]);}
    for(int i=0;i<9;++i) {
        for(int k=0;k<5;++k)ff[i][k]=opts[i].at(false,unit(k+1));
        for(int j=0;j<9;++j){
            xx[i][j]=opts[i].at(true,p[j]);
            for(int k=0;k<9;++k)for(int l=0;l<9;++l)minors[i][j][k][l]=dual(p[i],p[j],p[k],p[l]);
        }
    }
    auto alt=[](const Row& b,int size){
        int v=0;
        for(int i=0;i<size;++i)for(int j=0;j<i;++j)v+=b[j]>b[i];
        return sign(v);
    };
    array<Big,3> sums{};
    Row b{0,1,2,3,4,5,6,7,8};
    do{
        auto [i,j,k,l,m,n,r,s,t]=b;
        array<const Expansion*,9> h{};
        // The third seed uses one potential. Move that potential to the end
        // of its determinant, contributing a factor (-1)^3.
        int det=dot(minors[l][m][r][s],p[t]);
        if(det && minors[t][i][j][k]!=zero){
            auto w=opts[t].at(false,minors[t][i][j][k]);
            int to[8]={s,l,j,s,j,i,n,r};
            for(int a=0;a<8;++a)h[b[a]]=&xx[b[a]][to[a]];
            h[t]=&w;
            sums[2]-=det*alt(b,8)*top(h);
        }
        h[i]=&xx[i][r];h[j]=&xx[j][s];h[k]=&xx[k][t];h[l]=&xx[l][n];
        if(h[i]->empty()||h[j]->empty()||h[k]->empty()||h[l]->empty())continue;
        // Expand the paired determinant along a single potential slot.
        if(minors[r][s][i][j]!=zero && minors[s][t][k][l]!=zero &&
           minors[s][r][n][m]!=zero){
            auto x=opts[r].at(false,minors[r][s][i][j]);
            auto y=opts[s].at(false,minors[s][t][k][l]);
            auto z=opts[n].at(false,minors[s][r][n][m]);
            h[r]=&x;h[s]=&y;h[n]=&z;
            if(!x.empty()&&!y.empty()&&!z.empty())for(int a=0;a<5;++a){
                if(ff[t][a].empty())continue;
                auto w=opts[m].at(false,dual(p[t],unit(a+1),p[r],p[m]));
                h[t]=&ff[t][a];h[m]=&w;
                sums[0]-=alt(b,4)*top(h);
            }
        }
        if(minors[s][t][j][m]!=zero && minors[t][r][k][n]!=zero &&
           minors[t][r][l][m]!=zero){
            auto x=opts[m].at(false,minors[s][t][j][m]);
            auto y=opts[n].at(false,minors[t][r][k][n]);
            auto z=opts[t].at(false,minors[t][r][l][m]);
            h[m]=&x;h[n]=&y;h[t]=&z;
            if(!x.empty()&&!y.empty()&&!z.empty())for(int a=0;a<5;++a){
                if(ff[r][a].empty())continue;
                auto w=opts[s].at(false,dual(p[r],unit(a+1),p[s],p[i]));
                h[r]=&ff[r][a];h[s]=&w;
                sums[1]+=alt(b,4)*top(h);
            }
        }
    }while(next_permutation(b.begin(),b.end()));
    return sums;
}
int main() {
    init();
    int p[]={2,3,4,5,-1,-2,-4,-3,-5,1},x[]={3,4,5,2,2,1,1,1,1,2};
    array<Wave,10> waves;
    for(int k=0;k<10;++k)waves[k]={unit(p[k]),unit(x[k])};
    cout<<"{\n";
    array<Big,3> total{};
    for(int i=0;i<9;++i)for(int j=i+1;j<10;++j) {
        auto [a,u]=waves[i];auto [b,v]=waves[j];
        Vec coeff=j<9?combine(dot(a,v),u,-dot(b,u),v):combine(-dot(b,u),v,-dot(v,u),a);
        if(coeff==zero)continue;
        Wave q{combine(1,a,1,b),coeff};
        array<Wave,9> test;
        int k=0;
        if(j<9)test[k++]=q;
        for(int t=0;t<10;++t)if(t!=i&&t!=j)test[k++]=waves[t];
        if(j==9)test[k++]=q;
        assert(k==9);
        auto r=response(test);
        cout<<"  \""<<i<<","<<j<<"\": [";
        for(int t=0;t<3;++t){
            r[t]*=sign(j<9?i+j-1:i);
            total[t]+=r[t];cout<<(t?", ":"")<<r[t];
        }
        cout<<"],"<<endl;
    }
    cout<<"  \"total\": ["<<total[0]<<", "<<total[1]<<", "<<total[2]<<"]\n}\n";
    assert((total==array<Big,3>{0,0,-8}));
}
