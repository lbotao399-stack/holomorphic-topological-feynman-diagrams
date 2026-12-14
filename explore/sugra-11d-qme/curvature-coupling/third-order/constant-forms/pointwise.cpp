// Original two cubic words, with the original ordering of the odd derivatives.
#define SUGRA_PHYSICAL_WORDS_ONLY
#include "../../../collaboration/five_theta/check_physical.cpp"
int main() {
    std::array<int,3> lengths;
    for (auto& n:lengths) std::cin>>n;
    topology(lengths);
    std::array<V,13> currents;
    std::array<V,12> momenta{};
    std::array<int,12> axes{};
    for(auto& row:currents)for(auto& a:row)std::cin>>a;
    for(int v=1;v<11;++v)for(auto& a:momenta[v])std::cin>>a;
    for(int v=1;v<11;++v)std::cin>>axes[v];
    if(!std::cin) return 1;
    for(int k=1;k<10;k+=2) {
        FlowPlans orientations(k);
        for(int mask=1;mask<1024;++mask) {
            auto& flows=orientations.by_sites[mask];
            if(flows.empty())continue;
            auto val=raw_numerator(flows,currents,axes,momenta);
            std::cout<<mask<<" "<<mod(val)<<"\n";
        }
    }
    return 0;
}
