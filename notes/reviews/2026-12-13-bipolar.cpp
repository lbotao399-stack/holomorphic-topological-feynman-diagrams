// Exhaust all orientations. Compute flow volumes by sixth differences of lattice counts.
#include <array>
#include <cassert>
#include <algorithm>
#include <iostream>
#include <vector>
using namespace std;
int tail[17], head[17], degree[12], arcs[12][3], outs[12], sums[12],ord[12], reach[12];
long long count_flows(int j) {
    if (j==11) return 1;
    int u=ord[j], s=sums[u];
    int v=arcs[u][0];
    if (outs[u]==1) {
        sums[v]+=s;
        auto total=count_flows(j+1);
        sums[v]-=s;
        return total;
    }
    assert(outs[u]==2);
    int w=arcs[u][1];
    long long total=0;
    for(int n=0;n<=s;n++){
        sums[v]+=n;
        sums[w]+=s-n;
        total+=count_flows(j+1);
        sums[v]-=n;
        sums[w]-=s-n;
    }
    return total;
}
int main(){
    int n;
    while(cin>>n){
        int a[17],b[17];
        for(int i=0;i<17;i++)cin>>a[i]>>b[i];
        vector<int> v(n),u(n);
        vector<array<int,3>> T(n);
        for(int i=0;i<n;i++)cin>>v[i]>>u[i];
        int count=0,vol=0;
        for(int mask=0;mask<(1<<17);mask++){
            bool ok=true;
            for(int j=0;j<17;j++)if(a[j]>=10||b[j]>=10) {
                int r=a[j]==11||b[j]==10;
                if (((mask>>j)&1)!=r){ok=false;break;}
            }
            if(!ok)continue;
            fill(degree,degree+12,0);
            fill(outs,outs+12,0);
            for(int j=0;j<17;j++){
                int r=(mask>>j)&1;
                tail[j]=r?b[j]:a[j];head[j]=r?a[j]:b[j];
                degree[head[j]]++;
                arcs[tail[j]][outs[tail[j]]++]=head[j];
            }
            // Kahn deletion of sources. Reject every additional source or sink.
            for(int j=0;j<10;j++)if(!degree[j]||!outs[j])ok=false;
            if(!ok)continue;
            ord[0]=10;
            int len=1;
            for(int i=0;i<len;i++){
                int w=ord[i];
                for(int k=0;k<outs[w];k++)if(--degree[arcs[w][k]]==0)ord[len++]=arcs[w][k];
            }
            if(len!=12)continue;
            assert(ord[11]==11);
            count++;
            // Boolean closure by intermediate vertex, no topological assumptions.
            for(int i=0;i<12;i++)reach[i]=1<<i;
            for(int j=0;j<17;j++)reach[tail[j]]|=1<<head[j];
            for(int i=0;i<12;i++)for(int j=0;j<12;j++)if(reach[j]>>i&1)reach[j]|=reach[i];
            long long f[7];
            for(int d=0;d<=6;d++){
                sums[10]=d;
                f[d]=count_flows(0);
            }
            for(int d=6;d;d--)for(int i=0;i<d;i++)f[i]=f[i+1]-f[i];
            assert(f[0]>0 && f[0]<=720);
            vol+=int(f[0]);
            for(int i=0;i<n;i++){
                int e=v[i],h=u[i];
                int j=0;
                if(e==h)j=(tail[e]==a[e]?1:2);
                else if(reach[head[e]]>>tail[h]&1)j=1;
                else if(reach[head[h]]>>tail[e]&1)j=2;
                T[i][j]+=int(f[0]);
            }
        }
        cout<<count<<' '<<vol;
        for(auto c:T)for(int x:c)cout<<' '<<x;
        cout<<'\n';
    }
}
