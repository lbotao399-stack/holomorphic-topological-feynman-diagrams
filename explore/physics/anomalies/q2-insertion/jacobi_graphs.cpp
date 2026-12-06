// Signed trivalent diagrams with fixed external labels, modulo the Jacobi relation.
#include <algorithm>
#include <array>
#include <iostream>
#include <map>
#include <stdexcept>
#include <tuple>
#include <vector>

using Triple = std::array<int, 3>;
using Diagram = std::vector<Triple>;

int sorting_sign(const std::array<std::pair<int, int>, 3>& values) {
    int sign = 1;
    for (int i = 0; i < 3; ++i)
        for (int j = i + 1; j < 3; ++j)
            if (values[i] > values[j]) sign = -sign;
    return sign;
}

struct Canonical {
    const Diagram& words;
    Diagram neighbors;
    Diagram key;
    int sign = 0;
    bool tadpole = false;

    explicit Canonical(const Diagram& diagram) : words(diagram), neighbors(diagram) {
        std::map<int, std::vector<std::pair<int, int>>> ends;
        for (int v = 0; v < int(words.size()); ++v)
            for (int j = 0; j < 3; ++j)
                ends[words[v][j]].emplace_back(v, j);
        for (const auto& [edge, pair] : ends) {
            if (edge < 0 && pair.size() == 1) continue;
            if (edge < 0 || pair.size() != 2) throw std::runtime_error("invalid edge multiplicity");
            auto [v, i] = pair[0];
            auto [w, j] = pair[1];
            if (v == w) tadpole = true;
            neighbors[v][i] = w;
            neighbors[w][j] = v;
        }
        if (!tadpole) refine(std::vector<int>(words.size(), 0));
    }

    void refine(std::vector<int> colors) {
        const int n = colors.size();
        for (;;) {
            std::vector<std::pair<int, Triple>> signatures;
            for (int v = 0; v < n; ++v) {
                Triple adjacent = neighbors[v];
                for (int& w : adjacent)
                    if (w >= 0) w = colors[w];
                std::sort(adjacent.begin(), adjacent.end());
                signatures.emplace_back(colors[v], adjacent);
            }
            auto unique = signatures;
            std::sort(unique.begin(), unique.end());
            unique.erase(std::unique(unique.begin(), unique.end()), unique.end());
            std::vector<int> next;
            for (const auto& s : signatures)
                next.push_back(std::lower_bound(unique.begin(), unique.end(), s) - unique.begin());
            if (next == colors) break;
            colors = next;
        }
        std::map<int, std::vector<int>> cells;
        for (int v = 0; v < n; ++v) cells[colors[v]].push_back(v);
        for (const auto& [color, vertices] : cells) {
            if (vertices.size() < 2) continue;
            for (int v : vertices) {
                auto split = colors;
                split[v] = n;
                refine(split);
            }
            return;
        }
        Diagram candidate(n);
        int orientation = 1;
        for (int v = 0; v < n; ++v) {
            std::array<std::pair<int, int>, 3> local;
            for (int j = 0; j < 3; ++j) {
                int w = neighbors[v][j];
                // Breaking a parallel-edge tie by its edge number at BOTH ends
                // changes the two vertex signs together under edge relabeling.
                local[j] = {w < 0 ? w : colors[w], words[v][j]};
            }
            orientation *= sorting_sign(local);
            std::sort(local.begin(), local.end());
            for (int j = 0; j < 3; ++j) candidate[colors[v]][j] = local[j].first;
        }
        if (key.empty() || candidate < key) {
            key = candidate;
            sign = orientation;
        } else if (candidate == key && orientation != sign) {
            sign = 0;
        }
    }
};

struct Presentation {
    std::map<Diagram, int> ids;
    std::vector<std::pair<Diagram, int>> representatives;

    int add(const Diagram& words) {
        Canonical form(words);
        if (form.tadpole) return 0;
        auto [it, first] = ids.emplace(form.key, int(ids.size()) + 1);
        int signed_id = form.sign * it->second;
        if (first) representatives.emplace_back(words, signed_id);
        return signed_id;
    }

    void relations() {
        // add() may extend this list. Every newly encountered diagram is visited.
        for (size_t at = 0; at < representatives.size(); ++at) {
            auto [words, initial] = representatives[at];
            std::map<int, std::vector<std::pair<int, int>>> ends;
            for (int v = 0; v < int(words.size()); ++v)
                for (int j = 0; j < 3; ++j)
                    if (words[v][j] >= 0) ends[words[v][j]].emplace_back(v, j);
            for (const auto& [edge, pair] : ends) {
                auto [v, i] = pair[0];
                auto [w, j] = pair[1];
                int a = words[v][(i+1)%3], b = words[v][(i+2)%3];
                int c = words[w][(j+1)%3], d = words[w][(j+2)%3];
                auto changed = words;
                changed[v] = {edge, b, c};
                changed[w] = {edge, a, d};
                int second = add(changed);
                changed[v] = {edge, c, a};
                changed[w] = {edge, b, d};
                int third = add(changed);
                std::cout << "R " << initial << ' ' << second << ' ' << third << '\n';
            }
        }
        int zero = 0;
        for (const auto& item : representatives) if (item.second == 0) ++zero;
        std::cout << "T " << representatives.size() << ' ' << zero << '\n';
    }
};

int main() {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    int n;
    if (!(std::cin >> n) || (n != 5 && n != 8 && n != 9)) return 2;
    Presentation graph_space;
    Diagram diagram(n);
    while (std::cin >> diagram[0][0]) {
        for (int v = 0; v < n; ++v)
            for (int j = 0; j < 3; ++j)
                if ((v || j) && !(std::cin >> diagram[v][j])) return 2;
        std::cout << "S " << graph_space.add(diagram) << '\n';
    }
    graph_space.relations();
}
