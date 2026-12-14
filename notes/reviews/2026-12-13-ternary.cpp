// Independent endpoint verification by straight-line edge compatibility.
// No disk lists, sign tests from assignments, or recursive grouping of points.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <bitset>
#include <climits>
#include <unordered_map>
#include <vector>
using namespace std;
using Mask = uint64_t;
using Triple = array<int,3>;
constexpr Mask bit(int j){return Mask(1)<<j;}
int bc(Mask s){return __builtin_popcountll(s);}
int first(Mask s){return __builtin_ctzll(s);}
int choose[7][7], rankCost[720], areaCost[11], treeCost[1<<19];
bitset<720> allowed[56][2];

template<int H> struct Verify {
    static constexpr int B=H+1,C=H+2, all=(1<<B)-2;
    int ix[9][9][9]{}, in[9][9][9]{}, o[9][9][9]{};
    int u[36], v[36], edges=0, adj[9]{};
    Mask ok[36]{};
    vector<Triple> triples;
    unordered_map<Mask,int> prices;
    long long ranks=0;

    Verify(){
        int j=0;
        for(int a=0;a<B;a++)for(int b=a+1;b<=B;b++)for(int c=b+1;c<=B;c++)
            ix[a][b][c]=j++;
        for(int c=2;c<=B;c++)for(int a=0;a<c;a++)for(int b=a+1;b<c;b++)
            triples.push_back({a,b,c});
        for(int a=0;a<C;a++)for(int b=a+1;b<=C;b++){
            if(!((bit(a)|bit(b))&all)){adj[a]|=bit(b);adj[b]|=bit(a);}
            else {u[edges]=a; v[edges++]=b;}
        }
        if(H==6) {
            array<int,7> r={0,1,2,3,4,5,6};
            int n=0;
            do{
                for(auto [a,b,c]:triples)for(int s:{0,1}){
                    int x=r[a]>r[b];
                    bool yes=(!s||x);
                    if(c<B){
                        int y=r[a]>r[c], z=r[b]>r[c];
                        yes=((s!=x)+(x!=y)+(y!=z)<=1);
                    }
                    if(yes)allowed[ix[a][b][c]][s].set(n);
                }
                n++;
            }while(next_permutation(r.begin()+1,r.end()));
        }
    }
    void visit(size_t j,Mask k){
        if(j==triples.size()){
            int p=0;
            if(H==6){
                bitset<720> r;
                r.set();
                for(int t=0;t<56;t++) r &= allowed[t][(k>>t)&1];
                if(r.none())return;
                ranks+=r.count();
                p=INT_MAX;
                for(size_t i=r._Find_first();i<720;i=r._Find_next(i))
                    p=min(p,rankCost[i]);
            }
            prices.emplace(k,p);
            return;
        }
        auto [a,b,c]=triples[j];
        int possible=(a==0 && c==B)?1:3;
        for(int i=0;i<a;i++){
            int x=(k>>ix[i][a][b])&1,y=(k>>ix[i][a][c])&1,z=(k>>ix[i][b][c])&1;
            if(x==z && x!=y)return;
            if(x!=z)possible &= 1<<z;
        }
        if(possible&1)visit(j+1,k);
        if(possible&2)visit(j+1,k|bit(ix[a][b][c]));
    }
    void load(Mask k){
        for(int a=0;a<C;a++)for(int b=a+1;b<C;b++)for(int c=b+1;c<=C;c++){
            int t= c==C || (k&bit(ix[a][b][c]));
            o[a][b][c]=o[b][c][a]=o[c][a][b]=t;
            o[b][a][c]=o[c][b][a]=o[a][c][b]=1-t;
        }
    }
    Mask reframe(Triple p){
        auto [a,b,c]=p;
        int s=o[a][b][c];
        int f[9]={a};
        f[B]=b;f[C]=c;
        for(int i=1;i<B;i++){
            int r=1;
            for(int j=1;j<B;j++) r+=j!=i && o[j][i][c]==s;
            assert(!f[r]);f[r]=i;
        }
        Mask y=0;
        for(auto [i,j,k]:triples)
            if(o[f[i]][f[j]][f[k]]==s)y|=bit(ix[i][j][k]);
        return y;
    }
    long long areas(){
        int hist[3][7]{};
        for(int a=0;a<C;a++)for(int b=a+1;b<C;b++)for(int c=b+1;c<=C;c++){
            int inside=0,s=o[a][b][c];
            for(int i=1;i<B;i++)
                if(i!=a&&i!=b&&i!=c&&o[a][b][i]==s&&o[b][c][i]==s&&o[c][a][i]==s)
                    inside|=bit(i);
            in[a][b][c]=in[b][c][a]=in[c][a][b]=in[b][a][c]=in[c][b][a]=in[a][c][b]=inside;
            int j=3-bc(all&(bit(a)|bit(b)|bit(c)));
            if(j<3)hist[j][bc(inside)]++;
        }
        int idx=0; long long price=0;
        for(int j=0;j<3;j++)for(int t=1;t<=H-3+j;t++)if(j!=2||t!=1){
            for(int n=t;n<=H;n++)
                price+=1LL*areaCost[idx]*choose[n][t]*hist[j][n];
            idx++;
        }
        return price;
    }
    int clique(Mask candidates,int left,int marks){
        if(!left)return bc(marks);
        if(bc(candidates)<left)return 0;
        // Clique branching on a pivot or a nonneighbor of it.
        int p=first(candidates);
        Mask add=candidates&~ok[p];
        int total=0;
        while(add){
            int e=first(add);add&=add-1;candidates^=bit(e);
            int i=u[e],j=v[e],m=marks;
            for(int z=adj[i]&adj[j];z;z&=z-1){
                int r=in[i][j][first(z)];
                if(r)m&=r;
            }
            if(m){
                adj[i]^=bit(j);adj[j]^=bit(i);
                total+=clique(candidates&ok[e],left-1,m);
                adj[i]^=bit(j);adj[j]^=bit(i);
            }
        }
        return total;
    }
    int disks(){
        for(int i=0;i<edges;i++)ok[i]=(bit(edges)-1)^bit(i);
        for(int i=1;i<edges;i++)for(int j=0;j<i;j++){
            int a=u[i],b=v[i],c=u[j],d=v[j];
            if(a!=c&&a!=d&&b!=c&&b!=d&&o[a][b][c]!=o[a][b][d]&&o[c][d][a]!=o[c][d][b]){
                ok[i]^=bit(j);ok[j]^=bit(i);
            }
        }
        return clique(bit(edges)-1,3*H,all);
    }
    struct Cell{int a,b,c,points,index;};
    // Insert in planar leaf order, recording preorder bits starting at the left.
    long long tree(int code,int len,Cell *cells,int n){
        if(!n){assert(len==19&&treeCost[code]!=INT_MIN);return treeCost[code];}
        long long sum=0;
        for(int i=0;i<n;i++){
            auto [a,b,c,pts,at]=cells[i];
            int after=len-at-1;
            int next=(code&((1<<after)-1))|((((code>>after)|1)<<3)<<after);
            Cell kids[6];
            for(int j=0;j<i;j++)kids[j]=cells[j];
            for(int q=pts;q;q&=q-1){
                int v=first(q), m=i, z=pts^bit(v);
                int x=in[v][b][c],y=in[a][v][c],w=in[a][b][v];
                assert((x|y|w)==z && !(x&y) && !(x&w) && !(y&w));
                if(x)kids[m++]={v,b,c,x,at+1};
                if(y)kids[m++]={a,v,c,y,at+2};
                if(w)kids[m++]={a,b,v,w,at+3};
                for(int j=i+1;j<n;j++){
                    kids[m]=cells[j];kids[m++].index+=3;
                }
                sum+=tree(next,len+3,kids,m);
            }
        }
        return sum;
    }
    void run(){
        visit(0,0);
        cerr<<H<<" masks "<<prices.size()<<" ranks "<<ranks<<"\n";
        for(auto [k,pr]:prices){
            load(k);
            long long rp=0;
            if(H==6){
                Triple p={0,B,C};
                bool smaller=false;
                do{
                    auto t=reframe(p);
                    if(t<k){smaller=true;break;}
                    rp+=prices.at(t);
                }while(next_permutation(p.begin(),p.end()));
                if(smaller)continue;
            }
            long long ap=areas(),tp=0;
            if(H==6){
                Cell root{0,B,C,all,0};
                tp=tree(0,1,&root,1);
            }
            cout<<H<<" "<<k<<" "<<disks()<<" "<<rp<<" "<<ap<<" "<<tp<<"\n";
        }
        if(H==6){assert(prices.size()==330948 && ranks==2930040);}
    }
};
int main(){
    for(int i=0;i<=6;i++){
        choose[i][0]=1;
        for(int j=1;j<=i;j++)choose[i][j]=choose[i-1][j]+choose[i-1][j-1];
    }
    int fourth[]={3,6,3,-4,4}; copy(fourth,fourth+5,areaCost);
    Verify<4>().run();
    for(int &p:rankCost)cin>>p;
    for(int &p:areaCost)cin>>p;
    fill(treeCost,treeCost+(1<<19),INT_MIN);
    int code,cost;
    while(cin>>code>>cost)treeCost[code]=cost;
    Verify<6>().run();
}
