// Independent cycle solve, divided differences and table contraction for an exceptional shape.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <unordered_map>
#include <vector>

using namespace std;
using u=uint32_t;
using l=uint64_t;
constexpr u p=1000003;
using Triple=array<u,3>;
using Powers=array<int,10>;
static int endpoint[10][2],edge[5][5],C[6][10],L[10];
static vector<Powers> perms;
static u inv[p];
inline u mul(u a,u b){ return l(a)*b%p; }
inline u minusprod(u a,u b,u c){return (a+l(p-b)*c)%p;}
static int index_at[10077696]; // 6^9
constexpr int total=683834;
static Triple columns[total];

static void initialize(){
    inv[1]=1;
    for(u i=2;i<p;i++)inv[i]=p-mul(p/i,inv[p%i]);
    int k=0;
    for(int i=0;i<5;i++)for(int j=i+1;j<5;j++){
        endpoint[k][0]=i; endpoint[k][1]=j;
        edge[i][j]=edge[j][i]=k++;
    }
    for(int i=4;i<10;++i){
        C[i-4][i]=1;
        C[i-4][endpoint[i][0]-1]=1;
        C[i-4][endpoint[i][1]-1]=-1;
    }
    array<int,5> a={0,1,2,3,4};
    do {
        Powers perm{};
        for(int i=0;i<10;++i)
            perm[i]=edge[a[endpoint[i][0]]][a[endpoint[i][1]]];
        perms.push_back(perm);
    } while(next_permutation(a.begin(),a.end()));
}

static u key(const Powers &a){
    u best=(1u<<30);
    for(const auto &perm:perms){
        u t=0;
        for(int j:perm)t=(t<<3)+(a[j]-1);
        best=min(best,t);
    }
    return best;
}

static bool support(const Powers &z){
    int s=0;
    for(int x:z){
        if(x<0||x>5)return false;
        s+=x;
    }
    if(s>15)return false;
    for(int i=0;i<5;++i){
        int star=0;
        for(int j=0;j<5;++j)if(j!=i)star+=z[edge[i][j]];
        if(s-star>12)return false;
        for(int j=i+1;j<5;++j)for(int k=j+1;k<5;++k)
            if(z[edge[i][j]]+z[edge[i][k]]+z[edge[j][k]]>9)return false;
    }
    return true;
}

struct Source {
    u f[18][9]={},q[18][18]={},a[4][3]={};
    u factor;
    void read(int orientation){
        factor=orientation==1 ? 1:p-1;
        for(int i=0;i<18;i++)q[i][i]=1;
        for(int i=0;i<4;i++)for(int j=0;j<3;j++){
            int x;cin>>x; a[i][j]=(x+p)%p;
        }
        int k=0;
        for(int e=0;e<10;e++) {
            for(int s=1;s<L[e];s++) {
                for(int j=0;j<3;j++){
                    int x;cin>>x;
                    for(int i=0;i<6;i++)f[6*j+i][k]=(p+x*C[i][e])%p;
                }
                factor=mul(factor,inv[s]);
                if(e%2)factor=p-factor;
                k++;
            }
        }
        assert(k==9);
        // Eliminate the nine fixed columns and keep all row operations.
        for(int j=0;j<9;j++){
            int i=j;while(i<18&&!f[i][j])i++;
            assert(i<18);
            if(i!=j){swap(f[i],f[j]);swap(q[i],q[j]);factor=p-factor;}
            factor=mul(factor,f[j][j]);
            for(int h=j+1;h<18;h++){
                u v=mul(f[h][j],inv[f[j][j]]);
                for(int m=j;m<9;m++)f[h][m]=minusprod(f[h][m],v,f[j][m]);
                for(int m=0;m<18;m++)q[h][m]=minusprod(q[h][m],v,q[j][m]);
            }
        }
    }
    u solve(u response[10][4],u weight) const {
        u d[9][9];
        for(int e=1;e<10;e++){
            u y[3];
            for(int i=0;i<3;i++){
                l t=0;
                for(int j=0;j<4;j++)t+=l(response[e][j])*a[j][i];
                y[i]=t%p;
            }
            for(int j=0;j<9;j++) {
                l t=0;
                for(int i=0;i<3;i++) {
                    int v=0;
                    for(int h=0;h<6;h++)v+=int(q[j+9][6*i+h])*C[h][e];
                    t+=l(v+6*int(p))*y[i];
                }
                d[j][e-1]=t%p;
            }
        }
        u result=mul(weight,factor);
        for(int j=0;j<9;j++){
            int i=j;while(i<9&&!d[i][j])i++;
            if(i==9)return 0;
            if(i!=j){swap(d[i],d[j]);result=p-result;}
            result=mul(result,d[j][j]);
            for(int h=j+1;h<9;h++){
                u v=mul(d[h][j],inv[d[j][j]]);
                for(int m=j+1;m<9;m++)d[h][m]=minusprod(d[h][m],v,d[j][m]);
            }
        }
        return result;
    }
} src[3];

static Triple evaluate(const Powers &x){
    // Cycle metric from the six triangles based at vertex zero.
    u t[10],A[6][10]={},scale=1;
    for(int i=0;i<10;i++){
        t[i]=inv[1+x[i]];
        for(int j=0;j<5;j++)scale=mul(scale,1+x[i]);
    }
    for(int i=0;i<6;i++){
        for(int j=0;j<6;j++){
            int v=0;
            for(int e=0;e<10;e++)v+=C[i][e]*C[j][e]*int(t[e]);
            A[i][j]=(v+10*int(p))%p;
        }
        for(int j=0;j<4;j++)A[i][6+j]=(p+int(t[j])*C[i][j])%p;
    }
    u U=1;
    for(int j=0;j<6;j++){
        assert(A[j][j]);
        U=mul(U,A[j][j]);
        u v=inv[A[j][j]];
        for(int k=j;k<10;k++)A[j][k]=mul(A[j][k],v);
        for(int i=0;i<6;i++)if(i!=j){
            u h=A[i][j];
            for(int k=j;k<10;k++)A[i][k]=minusprod(A[i][k],h,A[j][k]);
        }
    }
    u response[10][4];
    for(int e=0;e<10;e++)for(int j=0;j<4;j++){
        int v=-(e==j);
        for(int i=0;i<6;i++)v+=C[i][e]*int(A[i][6+j]);
        response[e][j]=(v+7*int(p))%p;
    }
    // The star current is minus the load on vertices 1,2,3,4. Express
    // the fourth load by balance using the independent sources at 0…3.
    for(auto &row:response){
        u z=row[3];
        for(int j=3;j>=0;j--)row[j]=(p+(j?row[j-1]:0)-z)%p;
    }
    for(int i=0;i<6;i++)scale=mul(scale,U);
    Triple out{};
    for(int j=0;j<3;j++)out[j]=src[j].solve(response,scale);
    return out;
}

static void interpolate(const vector<int> &codes) {
    // Convert all axes to Newton form before converting any to monomials.
    for(int phase=0;phase<2;phase++)for(int stride=1;stride<10077696;stride*=6)for(int n:codes)if((n/stride)%6==0){
        Triple *a[6]={};
        int m=0;
        while(m<6&&index_at[n+m*stride]){
            a[m]=&columns[index_at[n+m*stride]-1];
            ++m;
        }
        if(!phase)for(int k=1;k<m;k++)for(int i=m-1;i>=k;i--)
            for(int j=0;j<3;j++)
                (*a[i])[j]=mul((p+(*a[i])[j]-(*a[i-1])[j])%p,inv[k]);
        if(phase)for(int k=m-2;k>=0;k--)for(int i=k;i<m-1;i++)
            for(int j=0;j<3;j++)
                (*a[i])[j]=minusprod((*a[i])[j],k+1,(*a[i+1])[j]);
    }
}

int main(){
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    initialize();
    int sign;cin>>sign;
    for(int &v:L)cin>>v;
    assert(L[0]==1);
    for(auto &s:src)s.read(sign);
    vector<int> codes;
    codes.reserve(total);
    for(int c=0;c<10077696;c++){
        int t=c;
        Powers z{};
        for(int i=1;i<=9;i++,t/=6)z[i]=t%6;
        if(!support(z))continue;
        assert(codes.size()<total);
        columns[codes.size()]=evaluate(z);
        codes.push_back(c);
        index_at[c]=codes.size();
    }
    assert(codes.size()==total);
    interpolate(codes);
    unordered_map<u,Triple> table;
    table.reserve(136940);
    for(int i=0;i<136940;i++){
        Powers a;for(int &v:a)cin>>v;
        Triple row;for(u &v:row)cin>>v;
        assert(cin && table.emplace(key(a),row).second);
    }
    int supported=0;
    l sums[3][3]={};
    int counts[3]={};
    for(int i=0;i<total;i++){
        int c=codes[i];
        Powers z{};z[0]=15;
        for(int j=1;j<10;j++,c/=6)z[0]-=(z[j]=c%6);
        if(!support(z)){
            assert(columns[i]==Triple{});
            continue;
        }
        ++supported;
        Powers a;
        for(int j=0;j<10;j++){
            a[j]=5+L[j]-z[j];
            assert(0<a[j]&&a[j]<9);
        }
        Triple row=table.at(key(a));
        for(int j=0;j<3;j++){
            counts[j]+=bool(columns[i][j]);
            for(int k=0;k<3;k++)sums[j][k]+=mul(columns[i][j],row[k]);
        }
    }
    assert(supported==518124);
    for(int j=0;j<3;j++){
        cout<<counts[j];
        for(int k=0;k<3;k++)cout<<' '<<sums[j][k]%p;
        cout<<'\n';
    }
}
