// Floating-point active-cut oracle. Never used as an exact checker.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <queue>
#include <utility>
#include <vector>

namespace {
constexpr int width = 7;
constexpr int all = (1 << width) - 1;
using Cut = std::array<int, width>;
using Weights = std::array<double, width>;

bool affine(const double* gram, int n, const Cut& cut, int bits,
            Weights& p, double& dist) {
    int ids[width], k = 0;
    for (int j = 0; j < width; ++j)
        if (bits & (1 << j)) ids[k++] = j;
    const auto G = [&](int i, int j) { return gram[cut[ids[i]] * n + cut[ids[j]]]; };
    if (k == 1) {
        p = {};
        p[ids[0]] = 1;
        dist = G(0, 0);
        return true;
    }
    const int m = k - 1;
    const double g00 = G(0, 0);
    double a[width][width] = {};
    for (int i = 0; i < m; ++i) {
        for (int j = 0; j < m; ++j) a[i][j] = G(i + 1, j + 1) - G(i + 1, 0) - G(0, j + 1) + g00;
        a[i][m] = g00 - G(i + 1, 0);
    }
    for (int j = 0; j < m; ++j) {
        int l = j;
        for (int i = j + 1; i < m; ++i)
            if (std::abs(a[i][j]) > std::abs(a[l][j])) l = i;
        if (std::abs(a[l][j]) < 1e-12) return false;
        for (int t = j; t <= m; ++t) std::swap(a[j][t], a[l][t]);
        for (int i = j + 1; i < m; ++i) {
            const double s = a[i][j] / a[j][j];
            for (int t = j + 1; t <= m; ++t) a[i][t] -= s * a[j][t];
        }
    }
    double sum = 0;
    p = {};
    for (int i = m - 1; i >= 0; --i) {
        double x = a[i][m];
        for (int j = i + 1; j < m; ++j) x -= a[i][j] * p[ids[j + 1]];
        x /= a[i][i];
        if (x < -1e-10) return false;
        p[ids[i + 1]] = x;
        sum += x;
    }
    if (sum > 1 + 1e-10) return false;
    p[ids[0]] = 1 - sum;
    dist = g00;
    for (int i = 1; i < k; ++i) dist -= p[ids[i]] * (g00 - G(i, 0));
    return true;
}

double closest(const double* gram, int n, const Cut& face, int k,
               Weights& best, double early = -1) {
    double d = 2;
    int full = (1 << k) - 1;
    for (int bits = full; bits; --bits) {
        Weights p;
        double s;
        if (!affine(gram, n, face, bits, p, s)) continue;
        if (bits == full || s < d) { best = p; d = s; }
        if (bits == full || d < early) break;
    }
    return d;
}

struct Oracle {
    int n, limit, keep, max_size;
    const int* omit;
    const double* gram;
    double c;
    int tested = 0, failures = 0;
    using Item = std::pair<double, Cut>;
    std::priority_queue<Item, std::vector<Item>, std::greater<Item>> heap;
    Cut face{};
    std::vector<std::vector<int>> future;

    Oracle(int n_, int limit_, int keep_, int max_size_, const int* omit_, const double* gram_, double c_)
        : n(n_), limit(limit_), keep(keep_), max_size(max_size_), omit(omit_), gram(gram_), c(c_), future(width + 1) {
        for (auto& v : future) v.reserve(n);
        for (int j = 0; j < n; ++j) future[0].push_back(j);
    }

    void dfs(int k, int covered) {
        int possible = covered;
        for (int a : future[k]) possible |= omit[a];
        if (possible != all) return;
        for (std::size_t pos = 0; pos < future[k].size() && tested < limit; ++pos) {
            const int a = future[k][pos], merged = covered | omit[a];
            if (merged == covered) continue;
            face[k] = a;
            bool redundant = false;
            for (int i = 0; i < k; ++i) {
                int o = 0;
                for (int j = 0; j <= k; ++j) if (i != j) o |= omit[face[j]];
                if ((o & omit[face[i]]) == omit[face[i]]) { redundant = true; break; }
            }
            if (redundant) continue;
            ++tested;
            if (k >= 2 || merged == all) {
                Weights p;
                const double d = closest(gram, n, face, k + 1, p, c * c);
                if (d <= c * c) continue;
                if (merged == all) {
                    ++failures;
                    Cut cut = face;
                    std::fill(cut.begin() + k + 1, cut.end(), -1);
                    heap.emplace(d, cut);
                    if (static_cast<int>(heap.size()) > keep) heap.pop();
                    continue;
                }
            }
            if (k + 1 >= max_size) continue;
            auto& next = future[k + 1];
            next.clear();
            for (std::size_t j = pos + 1; j < future[k].size(); ++j) {
                const int b = future[k][j];
                if (gram[a * n + b] > 2 * c * c - 1) next.push_back(b);
            }
            dfs(k + 1, merged);
        }
    }
};
}  // namespace

extern "C" int scan(int n, const double* gram, const int* omit, double c,
                    int limit, int keep, int max_size, int* counts, int* cuts, double* d) {
    Oracle oracle(n, limit, keep, std::clamp(max_size, 2, width), omit, gram, c);
    oracle.dfs(0, 0);
    counts[0] = oracle.tested;
    counts[1] = oracle.failures;
    int i = static_cast<int>(oracle.heap.size());
    for (int j = i - 1; j >= 0; --j) {
        const auto& [dist, cut] = oracle.heap.top();
        d[j] = dist;
        std::copy(cut.begin(), cut.end(), cuts + j * width);
        oracle.heap.pop();
    }
    return i;
}

extern "C" void project(int n, const double* gram, int m, const int* cuts,
                        double* d, double* weights) {
    for (int i = 0; i < m; ++i) {
        Cut cut;
        std::copy(cuts + i * width, cuts + (i + 1) * width, cut.begin());
        const int k = static_cast<int>(std::find(cut.begin(), cut.end(), -1) - cut.begin());
        Weights p;
        d[i] = closest(gram, n, cut, k, p);
        std::copy(p.begin(), p.end(), weights + i * width);
    }
}
