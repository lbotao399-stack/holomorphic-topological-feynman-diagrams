// Six-position Ward modules in dimension five. C++17 with optional OpenMP.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <utility>
#include <vector>
using namespace std;
constexpr int p=251, n=1<<18;
using Vec = vector<int16_t>;
using Perm = array<int,6>;
using Row = array<int,5>;

int mod(int x){return (x%p+p)%p;}
int eps(Row a) {
    int s=1;
    for(int i=0;i<5;i++) for(int j=0;j<i;j++){
        if(a[i]==a[j])return 0;
        if(a[i]<a[j])s=-s;
    }
    return s;
}

// q_i=e^i, q_5=sum e^i. Slot 5 uses the basis e_j-e_0, e^j for j=1,...,4.
struct Term{int pos,dst,src,sign;};
struct Op {
    vector<Term> terms;
    void wedge(int a,int b) {
        for(int i=0;i<6;i++) for(int j=0;j<4;j++) for(int k=0;k<4;k++){
            int x=(i==5?j+1:j+(j>=i)),y=(i==5?k+1:k+(k>=i));
            int d=0;
            for(int l=0;l<5;l++) if(i==5||i==l)d+=eps({x,a,b,l,y});
            auto ev=[&](int u,int v){return int(u==v)-int(i==5&&v==0);};
            int e=ev(x,a)*ev(y,b)-ev(x,b)*ev(y,a);
            if(d)terms.push_back({i,j,4+k,d});
            if(e)terms.push_back({i,4+j,k,e});
        }
    }
    Vec apply(const Vec &v) const {
        Vec out(n);
        // At most four wedges, six slots and four source entries per row.
        // The largest sum before reduction has magnitude <= 96 * 250.
        for(auto t:terms){
            assert(t.sign==1 || t.sign==-1);
            int w=1<<(3*(5-t.pos));
            for(int j=0;j<n;j+=8*w){
                // Each preceding octal digit 0..3 is an odd vector.
                int parity=__builtin_parity(unsigned(j)&0444444u)^(t.pos&1);
                int s=parity?-t.sign:t.sign;
                for(int k=0;k<w;k++)out[j+w*t.dst+k]+=s*v[j+w*t.src+k];
            }
        }
        for(auto &x:out)x=mod(x);
        return out;
    }
};
Op rad[4],A[3],B[3];
int lambda[3];
void init(){
    for(int j=1;j<5;j++) for(int i=0;i<5;i++)if(i!=j)
        rad[j-1].wedge(i,j);
    for(int j=2;j<5;j++){
        int r=(j-1)%3+2,s=j%3+2;
        A[j-2].wedge(1,j); B[j-2].wedge(r,s);
        lambda[j-2]=2*eps({0,1,j,r,s});
        assert(lambda[j-2]==2);
    }
}

Vec seed(Perm perm,int a){
    const Row rows[6]={{0,2,3,5,7},{6,0,4,3,1},{3,-2,0,4,5},{1,2,3,0,4},{2,5,7,8,0},{0,3,5,1,6}};
    // With the six chosen momenta every five make a basis.
    // Convert each row from the permuted basis back to the original one.
    int missing=perm[5];
    int loc[6][8]={};
    for(int i=0;i<6;i++){
        int q=perm[i];
        bool form=i>=6-a;
        Row z=rows[i],u={};
        if(form){
            for(int j=0;j<5;j++)for(int k=0;k<5;k++)if(perm[j]==k||perm[j]==5)u[k]+=z[j];
        }else{
            assert(i<5);
            for(int j=0;j<5;j++){
                if(perm[j]!=5)u[perm[j]]=z[j];
                if(missing!=5)u[missing]+=(perm[j]==5?1:-1)*z[j];
            }
            int d=0;
            for(int j=0;j<5;j++) if(q==j||q==5)d+=u[j];
            assert(!d);
        }
        for(int j=0;j<4;j++){
            int x=q==5?j+1:j+(j>=q);
            loc[q][4*int(form)+j]=mod(u[x]-(q==5&&form?u[0]:0));
        }
    }
    Vec out(n);out[0]=1;
    for(int q=0;q<6;q++){
        for(int j=(1<<(3*q))-1;j>=0;j--)
            for(int k=7;k>=0;k--)out[8*j+k]=out[j]*loc[q][k]%p;
    }
    return out;
}

using Projection=array<Vec,8>;
// At stage l branch on A_l or -A_l B_l = B_l A_l - 2.
void project(int l,const Vec&v,int idx,Projection& out){
    if(l==3){
        auto &r=out[idx];
        for(int x:{2,4})for(int y:{0,5})for(int z=0;z<512;z++){
            int i=(((x*8+y)*8+3)*512)+z;
            r.push_back(v[i]);
        }
        return;
    }
    Vec u=A[l].apply(v);
    project(l+1,u,idx*2,out);
    auto w=B[l].apply(u);
    for(int i=0;i<n;i++)w[i]=mod(w[i]-lambda[l]*v[i]);
    project(l+1,w,idx*2+1,out);
}

struct Rank{
    vector<Vec> piv;
    int count=0;
    Rank():piv(2048){}
    void add(Vec v){
        for(int i=0;i<2048;i++){
            int a=v[i];
            if(!a)continue;
            auto &w=piv[i];
            if(w.empty()){
                int b=1;while(a*b%p!=1)b++;
                for(int j=i;j<2048;j++)v[j]=v[j]*b%p;
                w=move(v);count++;return;
            }
            for(int j=i;j<2048;j++)v[j]=(v[j]+(p-a)*w[j])%p;
        }
    }
};

int main(){
    init();
    Perm perm={0,1,2,3,4,5};
    vector<Perm> order;
    do{order.push_back(perm);}while(next_permutation(perm.begin(),perm.end()));
    for(int a=1;a<=3;a++){
        Rank rank;
        for(int k=0;k<256&&rank.count<2048;k+=32){
            vector<Projection> out(32);
            #ifdef _OPENMP
            #pragma omp parallel for
            #endif
            for(int i=0;i<32;i++){
                auto v=seed(order[(k+i)*173%720],a);
                for(auto &g:rad)v=g.apply(v);
                project(0,v,0,out[i]);
            }
            for(auto &pr:out)for(auto &v:pr)rank.add(move(v));
            cout<<"potential rows "<<a<<" after "<<k+32<<" permutations rank "<<rank.count<<endl;
        }
        if(rank.count!=2048)return 1;
    }
    cout<<"All checks passed"<<endl;
}
