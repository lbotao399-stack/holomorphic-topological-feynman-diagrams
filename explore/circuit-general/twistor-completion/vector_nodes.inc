// Transpose the fixed exact cubature once. Padding has zero integration weight.
const int groups = (node_count+7)/8;
const lanes vp=_mm512_set1_epi64(prime), vc=_mm512_set1_epi64((word(1)<<31)-prime);
const lanes vm=_mm512_set1_epi64((word(1)<<31)-1);
const lanes vone=_mm512_set1_epi64(1), vzero=_mm512_setzero_si512();
std::vector<lanes> vector_nodes(std::size_t(groups)*blocks), vector_weights(groups);
alignas(64) word buffer[8];
for (int group=0;group<groups;++group) {
    for (int b=0;b<blocks;++b) {
        for (int lane=0;lane<8;++lane) {
            int node=group*8+lane;
            buffer[lane]=nodes[(node<node_count?node:0)*blocks+b];
        }
        vector_nodes[std::size_t(b)*groups+group]=_mm512_load_si512(buffer);
    }
    for (int lane=0;lane<8;++lane) {
        int node=group*8+lane;
        buffer[lane]=node<node_count?weights[node]:0;
    }
    vector_weights[group]=_mm512_load_si512(buffer);
}
