// Reuse the earlier, independent point-order and price check only.
#include "orientation.hpp"
#include <map>
using namespace std;
constexpr int N=55239;
using Bits=bitset<N>;
Bits face[9*9*9];
constexpr int code(int a,int b,int c){return (a*9+b)*9+c;}
struct Row{int pivot,sign;array<int,6> t;};
struct Disk{Mask edges=0;array<int,13> t;vector<Row> rows;};
using P=array<int,9>;

int pivots(vector<Mask> const& v){
    // Group by the 20 edges common to a pair of flip neighbors.
    int n=int(v.size()), pairs=0;
    if(n<2)return n;
    vector<vector<int>> ns(n);
    unordered_map<Mask,int> marks;
    for(int i=0;i<n;i++){
        if(i)assert(v[i-1]<v[i]);
        for(Mask t=v[i];t;t&=t-1){
            Mask k=v[i]^bit(first(t));
            auto [it,inserted]=marks.emplace(k,i);
            if(!inserted){
                int j=it->second;
                assert(j>=0 && j!=i);
                ns[j].push_back(i);
                ns[i].push_back(j);
                it->second=-1;
            }
        }
    }
    vector<int> degree;
    for(auto &g:ns)degree.push_back(int(g.size()));
    for(;;){
        int x=-1,y=-1;
        for(int i=0;i<n;i++)if(degree[i]>0&&(x<0||degree[i]<degree[x]))x=i;
        if(x<0)break;
        for(int i:ns[x])if(degree[i]>0&&(y<0||make_pair(degree[i],i)<make_pair(degree[y],y)))y=i;
        assert(y>=0 && bc(v[x]^v[y])==2);
        for(int i:{x,y}){
            degree[i]=-1;
            for(int j:ns[i])if(degree[j]>0)degree[j]--;
        }
        pairs++;
    }
    return n-pairs;
}

int main(){
    for(int i=0;i<=6;i++){
        choose[i][0]=1;
        for(int j=1;j<=i;j++)choose[i][j]=choose[i-1][j]+choose[i-1][j-1];
    }
    for(int &x:rankCost)cin>>x;
    for(int &x:areaCost)cin>>x;
    fill(treeCost,treeCost+(1<<19),INT_MIN);
    for(int i=0;i<1428;i++){
        int key,val;cin>>key>>val; treeCost[key]=val;
    }
    Verify<6> h;
    h.visit(0,0);
    vector<long long> price,square(N);
    for(auto [k,pr]:h.prices){
        h.load(k);
        Triple p={0,7,8};
        long long value=0;
        bool skip=false;
        do{
            Mask t=h.reframe(p);
            if(t<k){skip=true;break;}
            value+=h.prices.at(t);
        }while(next_permutation(p.begin(),p.end()));
        if(skip)continue;
        Verify<6>::Cell base{0,7,8,h.all,0};
        value+=6*h.areas();
        value+=6*h.tree(0,1,&base,1);
        for(int i=0;i<9;i++)for(int j=0;j<9;j++)for(int l=0;l<9;l++)
            if(h.o[i][j][l])face[code(i,j,l)].set(price.size());
        price.push_back(value);
    }
    assert(price.size()==N);
    map<Mask,vector<Disk>> pool;
    for(int n;cin>>n;){
        array<Triple,13> tri;
        for(auto &t:tri)for(int &x:t)cin>>x;
        array<pair<int,int>,3> pairs;
        for(auto &[x,y]:pairs)cin>>x>>y;
        vector<pair<pair<int,int>,array<Triple,6>>> cols(n);
        for(auto &[z,list]:cols){
            cin>>z.first>>z.second;
            for(auto &t:list)for(int &x:t)cin>>x;
        }
        assert(cin);
        if(!n)continue;
        P p={0,7,8,1,2,3,4,5,6};
        do{
            auto edge=[&](int i,int j){
                int x=min(p[i],p[j]),y=max(p[i],p[j]);
                return bit((y*(y-1))/2+x);
            };
            auto ix=[&](Triple v){return code(p[v[0]],p[v[1]],p[v[2]]);};
            // Discard if any oriented face including the vertical corner is reversed.
            bool ok=true;
            for(auto [a,b,c]:tri)if((a==2&&p[b]>p[c])||(b==2&&p[c]>p[a])||(c==2&&p[a]>p[b]))ok=false;
            if(!ok)continue;
            Disk d;
            for(int i=0;i<13;i++){
                auto [a,b,c]=tri[i];
                d.edges |= edge(a,b)|edge(a,c)|edge(b,c);
                d.t[i]=ix(tri[i]);
            }
            assert(bc(d.edges)==21);
            transform(cols.begin(),cols.end(),back_inserter(d.rows),[&](auto &c){
                Row r;
                r.pivot=p[3+c.first.first]-1;
                r.sign=c.first.second;
                transform(c.second.begin(),c.second.end(),r.t.begin(),ix);
                return r;
            });
            Mask key=0;
            for(auto [x,y]:pairs)key|=edge(x,y);
            pool[key].push_back(move(d));
        }while(next_permutation(p.begin()+3,p.end()));
    }
    assert(pool.size()==15);
    long long retained=0,irreducible=0,maximum=0;
    for(auto &[key,ds]:pool){
        sort(ds.begin(),ds.end(),[](auto &a,auto &b){return a.edges<b.edges;});
        vector<vector<unsigned>> good(N);
        for(unsigned j=0;j<ds.size();j++){
            auto const& d=ds[j];
            Bits f=face[d.t[0]];
            for(int r=1;r<13;r++)f&=face[d.t[r]];
            if(f.none())continue;
            retained++;
            for(auto a=f._Find_first();a<N;a=f._Find_next(a)){
                unsigned who=0;
                for(auto const& r:d.rows){
                    int k=r.sign;
                    for(int t:r.t)if(!face[t].test(a))k=-k;
                    if(k>0)who|=1U<<r.pivot;
                }
                if(who)good[a].push_back((j<<6)|who);
            }
        }
        for(int i=0;i<N;i++){
            int upper=INT_MAX;
            for(int pivot=0;pivot<6;pivot++){
                vector<Mask> v;
                for(unsigned z:good[i])if(z&bit(pivot))v.push_back(ds[z>>6].edges);
                upper=min(upper,pivots(v));
                if(!upper)break;
            }
            square[i]+=1LL*upper*upper;
            irreducible+=upper;
            maximum=max(maximum,(long long)upper);
        }
    }
    long long gap=LLONG_MIN;
    for(int i=0;i<N;i++)gap=max(gap,600*square[i]-price[i]);
    cout<<retained<<" "<<N<<" "<<*max_element(square.begin(),square.end())<<" "<<gap
        <<" "<<irreducible<<" "<<maximum<<"\n";
}
