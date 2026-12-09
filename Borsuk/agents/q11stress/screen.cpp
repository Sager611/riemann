// Exact graph-only pilot for the anchored quotient Q (SCREENS.md).
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <set>
#include <string_view>
#include <utility>
#include <vector>

using Mask = std::uint32_t;
constexpr std::size_t N = 20;
constexpr Mask bit(std::size_t v) { return Mask{1} << v; }
constexpr Mask all = bit(N) - 1;
using Graph = std::array<Mask, N>;
std::size_t first(Mask s) { return static_cast<std::size_t>(std::countr_zero(s)); }
int size(Mask s) { return std::popcount(s); }

Graph quotient() {
    Graph g{};
    const auto edge = [&](std::size_t v, std::size_t w) { g[v] |= bit(w); g[w] |= bit(v); };
    std::array<std::array<std::size_t, 5>, 5> blocks{};
    for (std::size_t i = 0; i < 5; ++i) {
        for (std::size_t j = 0; j < i; ++j) edge(i, j);
        blocks[i] = {(i + 4) % 5, (i + 1) % 5, 5 + 3 * i, 6 + 3 * i, 7 + 3 * i};
        for (std::size_t j = 0; j < 5; ++j) edge(blocks[i][j], blocks[i][(j + 1) % 5]);
    }
    for (std::size_t i = 0; i < 5; ++i)
        for (const auto v : blocks[i])
            for (const auto w : blocks[(i + 1) % 5]) edge(v, w);
    return g;
}

Mask common(const Graph& g, Mask s) {
    Mask out = all;
    for (; s; s &= s - 1) out &= g[first(s)];
    return out;
}
int edges(const Graph& g, Mask s) {
    int result = 0;
    for (Mask v = s; v; v &= v - 1) result += size(g[first(v)] & s);
    return result / 2;
}
bool alpha2(const Graph& g, Mask s) {
    for (Mask v = s; v; v &= v - 1) {
        Mask rem = (v & (v - 1)) & ~g[first(v)];
        for (; rem; rem &= rem - 1)
            if ((rem & (rem - 1)) & ~g[first(rem)]) return false;
    }
    return true;
}
bool bipartite(const Graph& g, Mask s) {
    Mask colour0 = 0, colour1 = 0;
    while (s & ~(colour0 | colour1)) {
        Mask wave = bit(first(s & ~(colour0 | colour1)));
        for (bool parity = false; wave; parity = !parity) {
            auto& own = parity ? colour1 : colour0;
            const Mask other = parity ? colour0 : colour1;
            own |= wave;
            Mask next = 0;
            for (Mask t = wave; t; t &= t - 1) next |= g[first(t)] & s;
            if (next & own) return false;
            wave = next & ~other;
        }
    }
    return true;
}
bool colour4(const Graph& g, Mask s, std::array<Mask, 4>& colours) {
    if (!s) return true;
    const std::size_t v = first(s);
    for (auto& c : colours) {
        if (c & g[v]) continue;
        const bool fresh = c == 0;
        c |= bit(v);
        if (colour4(g, s ^ bit(v), colours)) return true;
        c ^= bit(v);
        if (fresh) break;
    }
    return false;
}

struct Screens {
    const Graph& g;
    std::vector<int> memo = std::vector<int>(bit(N), -1);

    int match(Mask s) {
        if (!s) return 0;
        if (memo[s] >= 0) return memo[s];
        const auto v = first(s);
        const Mask rem = s ^ bit(v);
        int best = match(rem);
        for (Mask t = rem & ~g[v]; t; t &= t - 1) {
            const int use_pair = 1 + match(rem ^ bit(first(t)));
            if (use_pair > best) best = use_pair;
        }
        return memo[s] = best;
    }
    int iota(Mask s) {
        int pairs = 0;
        for (Mask t = s; t; t &= t - 1) {
            const auto v = first(t);
            const Mask non = s & ~g[v] & ~bit(v);
            if (size(non) == 1 && (non & t) && (s & ~g[first(non)] & ~non) == bit(v)) ++pairs;
        }
        return size(s) - match(s) + pairs;
    }
    std::string_view test_link(Mask s, int dim) {
        if (dim == 0 && size(s) > 1) return "A";
        if (dim == 1 && edges(g, s) > 1) return "B";
        for (Mask t = s; t; t = (t - 1) & s) {
            if (dim == 2 && edges(g, t) > size(t)) return "C";
            if (dim == 3 && edges(g, t) > 2 * size(t) - 2) return "D-density";
            if (dim == 3 && (t & bit(first(s))) && !bipartite(g, t) && !bipartite(g, s ^ t))
                return "D-disjoint";
            if (dim >= 1 && size(t) > dim + 1 && alpha2(g, t) && size(t) - match(t) > dim + 1)
                return "E";
        }
        std::array<Mask, 4> colours{};
        if (dim == 3 && !colour4(g, s, colours)) return "D-colours";
        return {};
    }
};

int main(int argc, char**) {
    auto g = quotient();
    if (argc > 1) { // Mutation: a K8 must trip both A and iota.
        for (std::size_t v = 0; v < 8; ++v)
            for (std::size_t w = 0; w < v; ++w) { g[v] |= bit(w); g[w] |= bit(v); }
    }
    Screens check{g};
    int max_iota = 0, alpha2_sets = 0, failures = 0, a_failures = 0;
    std::set<std::pair<Mask, int>> links;
    for (Mask s = 1; s <= all; ++s) {
        if (alpha2(g, s)) {
            ++alpha2_sets;
            const int i = check.iota(s);
            if (i > max_iota) max_iota = i;
        }
        if (size(s) > 6) continue;
        Mask t = s;
        for (; t; t &= t - 1) if (size(s & ~g[first(t)]) > 2) break;
        if (t) continue;
        const Mask link = common(g, s);
        const int dim = 6 - size(s);
        if (size(link) < 2 || !links.emplace(link, dim).second) continue;
        const auto bad = check.test_link(link, dim);
        if (bad == "A") ++a_failures;
        if (!bad.empty() && ++failures <= 5)
            std::cout << bad << " anchor_mask=" << s << " link_mask=" << link
                      << " link_vertices=" << size(link) << " link_edges=" << edges(g, link) << '\n';
    }
    std::cout << "edges=" << edges(g, all) << " alpha2_sets=" << alpha2_sets << " iota=" << max_iota
              << " distinct_links=" << links.size() << " violations=" << failures << " A=" << a_failures << '\n';
    if (argc > 1 && (a_failures == 0 || max_iota < 8)) return 2;
    return (failures == 0 && max_iota <= 7) ? 0 : 1;
}
