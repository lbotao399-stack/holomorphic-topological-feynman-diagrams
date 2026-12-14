/* Projective logarithmic volume by triangular Stokes equations.
   See README.md for coefficient recurrences and rigorous error propagation. */
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <string>
#include <utility>
#include <vector>
using namespace std;

using Z=__int128_t;
using Index=pair<int,int>;
using Row=array<unsigned char,6>;
using Matrix=array<Row,5>;
using Step=vector<Index>;
constexpr int PREC=84, N=126, LOGS=48, HALVES=9;
constexpr Z ONE=Z(1)<<PREC;
string decimal(Z x) {
    if(x<0)return "-"+decimal(-x);
    if(x<10)return string(1,char('0'+x));
    return decimal(x/10)+char('0'+x%10);
}

struct Node {
    int a,b;                 // det(A + delta s 1^t) = const (a + b delta)
    Step lower;
    Z value=0;
};
struct Target {
    int n,m;
    string graph;
    Step terms;
};
vector<Target> graphs;
map<Matrix,Index> seen[6];
vector<Node> nodes[6];

int determinant(int s[5][5],int m) {
    int d=1,sg=1;
    for(int i=0;i<m-1;i++){
        int j=i;
        while(j<m && !s[j][i])j++;
        if(j==m)return 0;
        if(j!=i){swap(s[i],s[j]);sg=-sg;}
        for(j=i+1;j<m;j++)for(int k=i+1;k<m;k++){
            int64_t u=int64_t(s[i][i])*s[j][k]-int64_t(s[j][i])*s[i][k];
            assert(u%d==0 && abs(u/d)<100000000);
            s[j][k]=u/d;
        }
        d=s[i][i];
    }
    return sg*s[m-1][m-1];
}

Index slopes(const Matrix& A,int m) {
    int s[5][5],t[5][5];
    for(int i=0;i<m;i++)for(int j=0;j<m;j++) {
        s[i][j]=A[i][j];
        t[i][j]=s[i][j]+A[i][5];
    }
    int a=determinant(s,m);
    int b=determinant(t,m)-a;
    if(!b)return {0,0};
    int g=(b>0 ? 1:-1)*gcd(a,b);
    return {a/g,b/g};
}

int canonical(Matrix& A,int m) {
    // Sort equal column signatures by trying every residual permutation.
    using Signature=array<short,5>;
    Signature tag[5]{};
    array<int,5> p{};
    for(int j=0;j<m;j++){
        p[j]=j;
        for(int i=0;i<m;i++)tag[j][i]=short(64*A[i][5]+A[i][j]);
        sort(tag[j].begin(),tag[j].end());
    }
    sort(p.begin(),p.begin()+m,[&](int a,int b){return tag[a]==tag[b]?a<b:tag[a]<tag[b];});
    Matrix best{};
    int parity=0;
    while(true) {
        Matrix B=A;
        int s=1;
        for(int i=0;i<m;i++){
            for(int j=0;j<m;j++)B[i][j]=A[i][p[j]];
            for(int j=0;j<i;j++)if(p[j]>p[i])s=-s;
        }
        for(int i=1;i<m;i++)for(int j=i;j>0;j--){
            if(B[j]==B[j-1])return 0;
            if(B[j]>B[j-1])break;
            swap(B[j],B[j-1]);s=-s;
        }
        if(!parity || B<best){best=B;parity=s;}
        else if(B==best && parity!=s)return 0;
        int hi=m;
        while(hi>0){
            int lo=hi-1;
            while(lo>0 && tag[p[lo-1]]==tag[p[hi-1]])lo--;
            if(next_permutation(p.begin()+lo,p.begin()+hi))break;
            hi=lo;
        }
        if(hi==0)break;
    }
    A=best;
    return parity;
}

Index insert_node(Matrix A,int m) {
    int parity=canonical(A,m);
    if(!parity)return {0,0};
    auto it=seen[m].find(A);
    if(it!=seen[m].end())return {it->second.first,parity*it->second.second};
    auto [a,b]=slopes(A,m);
    if(!b){seen[m][A]={0,0};return {0,0};}
    map<int,int> lower;
    if(m>1)for(int i=0;i<m;i++)for(int j=0;j<m;j++){
        Matrix B{};
        int u=0;
        for(int r=0;r<m;r++)if(r!=i){
            int v=0,g=A[r][5];
            for(int c=0;c<m;c++)if(c!=j) {
                g=gcd(g,int(A[r][c]));
                B[u][v++]=A[r][c];
            }
            B[u][5]=A[r][5];
            for(auto& x:B[u])x/=g;
            u++;
        }
        auto [idx,sg]=insert_node(B,m-1);
        lower[idx]+=(i+j)%2 ? -sg:sg;
    }
    Step step;
    for(auto [i,w]:lower)if(w)step.emplace_back(i,w);
    int index=int(nodes[m].size());
    seen[m][A]={index,1};
    nodes[m].push_back({a,b,move(step)});
    return {index,parity};
}

void read_targets() {
    int q;
    cin>>q;
    for(int g=0;g<q;g++){
        Target targ{};
        int tot;
        cin>>targ.n>>targ.graph>>tot;
        int m=targ.m=targ.n+1-targ.n%2;
        map<int,int> accum;
        for(int u=0;u<tot;u++){
            Matrix A{};
            int w;
            string code;
            cin>>w>>code;
            assert(cin && int(code.size())==m*m);
            for(int r=0;r<m;r++)for(int c=0;c<m;c++){
                A[r][c]=code[r*m+c]-'0';
                A[r][5]+=A[r][c];
            }
            auto [i,s]=insert_node(A,m);
            accum[i]+=w*s;
        }
        for(auto [i,w]:accum)if(w)targ.terms.emplace_back(i,w);
        graphs.push_back(move(targ));
    }
    for(int m=1;m<=5;m++) {
        int slope=0,ma=0,mb=0;
        for(auto& node:nodes[m]) {
            int a=abs(node.a),b=node.b;
            assert(!a || b<=32*a);
            ma=max(ma,a); mb=max(mb,b);
            if(a)slope=max(slope,(b+a-1)/a);
        }
        cerr<<"size "<<m<<" count "<<nodes[m].size()<<" a "<<ma<<" b "<<mb<<" b/a <= "<<slope<<"\n";
        seen[m].clear();
    }
}

using Power=array<Z,N+1>;
void advance(int half){
    // At half=0 move from infinity to delta=2. Then halve delta.
    vector<Power> previous;
    for(int m=1;m<=5;m++){
        vector<Power> current(m<5 ? nodes[m].size():0);
        size_t id=0;
        for(Node& node:nodes[m]){
            Power J{};
            J[0]=half ? node.value : m==1 ? ONE:0;
            for(auto [i,w]:node.lower){
                const Power& V=previous[i];
                int t=half?0:1;
                if(w==1)for(int k=1;k<=N;k++)J[k]-=V[k-1+t];
                else if(w==-1)for(int k=1;k<=N;k++)J[k]+=V[k-1+t];
                else for(int k=1;k<=N;k++)J[k]-=V[k-1+t]*w;
            }
            for(int k=1;k<=N;k++)J[k]/=half ? 2*k:k;
            node.value=accumulate(J.begin(),J.end(),Z(0));
            if(m==5)continue;
            int a=node.a,b=node.b;
            int p=half==1 ? 2:1, q=half<2 ? 1 : 1<<(half-2);
            int A=half ? 2*(a*q+b*p) : 2*b;
            int B=half ? -b*p:a;
            int C=half ? 2*b*p:2*b;
            Power& V=current[id++];
            if(abs(A)>=abs(B)){
                Z prev=0;
                for(int k=0;k<=N;k++)prev=V[k]=(C*J[k]-B*prev)/A;
            } else {
                V[N]=0;
                for(int k=N;k>0;k--)V[k-1]=(C*J[k]-A*V[k])/B;
            }
        }
        previous=move(current);
    }
}

template<int DEG> using Series=array<array<Z,DEG>,LOGS+1>;

template<int m> void endpoint(vector<Series<m-1>> previous) {
    vector<Series<m>> current(m<5 ? nodes[m].size():0);
    size_t id=0;
    for(Node& node:nodes[m]){
        Series<m> J{};
        for(auto [i,w]:node.lower){
            const Series<m-1>& V=previous[i];
            for(int k=0;k<=LOGS;k++)for(int d=0;d<m-1;d++)J[k][d]+=V[k][d]*w;
        }
        for(int d=m-1;d>0;d--)J[0][d]=J[0][d-1]/d;
        J[0][0]=node.value;
        for(int k=1;k<=LOGS;k++){
            for(int d=m-2;d>=0;d--)J[k][d]=(J[k][d]-(d+1)*J[k][d+1])/k;
            J[0][0]-=J[k][0];
        }
        node.value=J[0][0];
        if constexpr(m<5){
            Series<m>& V=current[id++];
            if(!node.a)V=J;
            else {
                int a=node.a*(1<<(HALVES-1)),b=node.b;
                for(int k=1;k<=LOGS;k++)for(int d=0;d<m;d++)
                    V[k][d]=b*(J[k-1][d]-V[k-1][d])/a;
            }
        }
    }
    vector<Series<m-1>>().swap(previous);
    if constexpr(m<5)endpoint<m+1>(move(current));
}

#ifndef SIMPLEX_LIBRARY
int main() {
    read_targets();
    for(int h=0;h<=HALVES;h++){
        advance(h);
        cerr<<"completed step "<<h<<"\n";
    }
    endpoint<1>({});
    for(const auto& graph:graphs) {
        int L=0;
        Z result=0;
        for(auto [i,w]:graph.terms){
            result+=nodes[graph.m][i].value*w;
            L+=abs(w);
        }
        cout<<graph.n<<" "<<graph.graph<<" "<<L<<" "<<decimal(result)<<"\n";
    }
}
#endif
