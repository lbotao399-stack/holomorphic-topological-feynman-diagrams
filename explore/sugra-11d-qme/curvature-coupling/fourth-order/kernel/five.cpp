// Balanced planar five-input differential. C++17, optional OpenMP.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
using namespace std;

constexpr int prime=127, chunk=64, maxk=16, R=4*maxk-4, W=R+12;
int mod(int x){return (x%prime+prime)%prime;}
int inverse(int x){int a=1;while(a*x%prime!=1)++a;return a;}

// Exterior powers of the letters of degree j and weights -j-2,...,j+2.
// Multiplication by (1-t z)(1-t/z) imposes planar momentum conservation.
int64_t exterior[6][R+1][2*W+1];
void characters(){
    exterior[0][0][W]=1;
    for(int j=1;j<=R;j++)for(int s=-j-2;s<=j+2;s+=2)
        for(int n=5;n>=1;n--)for(int r=R;r>=j;r--)
            for(int t=-(r-j+2*n-2);t<=r-j+2*n-2;t++)
                exterior[n][r][W+t+s]+=exterior[n-1][r-j][W+t];
}
int64_t planar(int n,int r,int t){
    return exterior[n][r][W+t]-exterior[n][r-1][W+t+1]
           -exterior[n][r-1][W+t-1]+exterior[n][r-2][W+t];
}
int dim(int n,int r){return int(planar(n,r,0)-planar(n,r,2));}

uint32_t state=1;
int draw(int n){
    state=1664525u*state+1013904223u;
    return int((uint64_t(state)*unsigned(n))>>32);
}
using Exponents=array<int,10>;
using Momentum=array<int,2>;
int bracket(Momentum x,Momentum y){return mod(x[0]*y[1]-x[1]*y[0]);}
int edge[5][5];
struct Perm{Exponents image;int inversions,sign;};
vector<Perm> perms;
void permutations(){
    int n=0;
    for(int i=0;i<5;i++)for(int j=i+1;j<5;j++)
        edge[i][j]=edge[j][i]=n++;
    array<int,5> p={0,1,2,3,4};
    do{
        Perm a={{},0,1};
        for(int i=0;i<5;i++)for(int j=i+1;j<5;j++){
            int t=edge[i][j];
            a.image[t]=edge[p[i]][p[j]];
            if(p[i]>p[j]){a.inversions|=1<<t;a.sign=-a.sign;}
        }
        perms.push_back(a);
    }while(next_permutation(p.begin(),p.end()));
}
Exponents random_exponents(int degree){
    // Stars and bars proposals. Require all five orders >= 3.
    for(;;){
        Exponents x={};
        int k=0,left=degree;
        for(int i=degree+9;i>0;i--){
            if(draw(i)<left){x[k]++;left--;}
            else k++;
        }
        int v[5]={};
        for(int i=0;i<5;i++)for(int j=i+1;j<5;j++){
            v[i]+=x[edge[i][j]];v[j]+=x[edge[i][j]];
        }
        if(*min_element(v,v+5)>=3)return x;
    }
}

struct alignas(64) Strip{uint16_t x[chunk];};
struct Fusion{
    Strip power[10][2*maxk+4];
    int factor[chunk];
};
struct Waves{
    Fusion f[15];
    array<Momentum,6> first{};
    void init(int degree){
        for(int m=0;m<chunk;m++){
            Momentum p[6]={};
            for(int i=0;i<5;i++)for(int j=0;j<2;j++){
                p[i][j]=draw(prime);p[5][j]-=p[i][j];
            }
            if(!m)copy_n(p,6,first.begin());
            int pos=0;
            for(int i=0;i<6;i++)for(int j=i+1;j<6;j++){
                auto &g=f[pos++];
                g.factor[m]=((i+j)%2?-1:1)*bracket(p[i],p[j]);
                Momentum q[5]={{p[i][0]+p[j][0],p[i][1]+p[j][1]}};
                int z=1;
                for(int h=0;h<6;h++)if(h!=i&&h!=j)q[z++]=p[h];
                for(int a=0;a<5;a++)for(int b=a+1;b<5;b++){
                    int t=edge[a][b],d=bracket(q[a],q[b]),w=1;
                    for(int l=0;l<=degree;l++){
                        g.power[t][l].x[m]=w;w=w*d%prime;
                    }
                }
            }
        }
    }
    void evaluate(const Exponents& x,int* dest)const{
        int nonzero[10],count=0,mask=0;
        for(int i=0;i<10;i++){
            if(x[i])nonzero[count++]=i;
            mask|=(x[i]&1)<<i;
        }
        alignas(64) int total[chunk]={};
        // Products are <= 126^2 before reduction, alternants <= 120*126
        // in magnitude, and the accumulated sums <= 15*126*120*126.
        for(auto &g:f){
            alignas(64) int16_t alt[chunk]={};
            for(auto &s:perms){
                int sign=__builtin_parity(unsigned(mask&s.inversions))?-s.sign:s.sign;
                int t=nonzero[0];
                Strip value=g.power[s.image[t]][x[t]];
                for(int h=1;h<count;h++){
                    t=nonzero[h];
                    auto &v=g.power[s.image[t]][x[t]];
                    for(int m=0;m<chunk;m++)
                        value.x[m]=uint16_t(value.x[m]*v.x[m])%prime;
                }
                for(int m=0;m<chunk;m++)alt[m]+=sign*value.x[m];
            }
            for(int m=0;m<chunk;m++)total[m]+=g.factor[m]*alt[m];
        }
        for(int m=0;m<chunk;m++)dest[m]=mod(total[m]);
    }
};
// Direct check on one wave per batch of columns. Permute actual momenta,
// with no precomputed edge maps, powers or edge reversal signs.
int direct(const Exponents& x,const array<Momentum,6>& p){
    int total=0;
    for(int i=0;i<6;i++)for(int j=i+1;j<6;j++){
        array<Momentum,5> q{};
        q[0]={p[i][0]+p[j][0],p[i][1]+p[j][1]};
        int z=1;
        for(int h=0;h<6;h++)if(h!=i&&h!=j)q[z++]=p[h];
        array<int,5> order={0,1,2,3,4};
        int alt=0;
        do{
            int term=1,idx=0;
            for(int a=0;a<5;a++)for(int b=a+1;b<5;b++){
                int w=bracket(q[order[a]],q[order[b]]);
                if(order[a]>order[b])term=-term;
                for(int t=0;t<x[idx];t++)term=term*w%prime;
                idx++;
            }
            alt+=term;
        }while(next_permutation(order.begin(),order.end()));
        total+=((i+j)%2?-1:1)*bracket(p[i],p[j])*alt;
    }
    return mod(total);
}
struct Rank{
    vector<vector<int>> piv;
    int count=0;
    explicit Rank(int rows):piv(rows){}
    void add(vector<int>&x){
        for(int i=0;i<int(piv.size());i++)if(x[i]){
            int a=x[i];
            auto& y=piv[i];
            if(y.empty()){
                int b=inverse(a);
                for(int j=i;j<int(piv.size());j++)x[j]=x[j]*b%prime;
                y=move(x);count++;return;
            }
            for(int j=i;j<int(piv.size());j++)x[j]=(x[j]+(prime-a)*y[j])%prime;
        }
    }
};
bool test(int k){
    int r=4*k-4,degree=2*k+3,d4=dim(4,r),d5=dim(5,r);
    int goal=d5-d4+1,batches=(goal+8+chunk-1)/chunk;
    state=1234567u+k;
    vector<Waves>waves(batches);
    for(auto &w:waves)w.init(degree);
    Rank rank(batches*chunk);
    int tried=0;
    while(rank.count<goal&&tried<8*goal+128){
        int size=max(12,goal-rank.count+12);
        vector<Exponents> exps(size);
        for(auto &x:exps)x=random_exponents(degree);
        vector<vector<int>> cols(size,vector<int>(chunk*batches));
        #ifdef _OPENMP
        #pragma omp parallel for
        #endif
        for(int i=0;i<size;i++)for(int b=0;b<batches;b++)
            waves[b].evaluate(exps[i],cols[i].data()+chunk*b);
        if(direct(exps[0],waves[0].first)!=cols[0][0])return false;
        for(auto &x:cols){
            tried++;rank.add(x);
            if(rank.count==goal)break;
        }
    }
    cout<<"k "<<k<<" r "<<r<<" dim4 "<<d4<<" dim5 "<<d5<<" waves "<<chunk*batches
        <<" columns "<<tried<<" rank "<<rank.count<<" target "<<goal<<endl;
    return rank.count==goal;
}
int main(){
    permutations();characters();
    cout<<"prime "<<prime<<" permutations "<<perms.size()<<endl;
    for(int k=5;k<=maxk;k++)if(!test(k))return 1;
}
