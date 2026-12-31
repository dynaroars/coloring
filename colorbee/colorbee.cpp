#include "parallel.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <random>
#include <string>
#include <vector>

struct Coloring {
    const std::vector<std::vector<int>>& adj;
    Clock::time_point deadline;
    std::mt19937 rng;
    std::vector<int> best_color;
    std::vector<std::vector<int>> elite;
    std::vector<int> elite_score;
    int n, best;
    Exchange* shared;

    Coloring(const std::vector<std::vector<int>>& graph, Clock::time_point end, unsigned seed, Exchange* exchange)
        : adj(graph), deadline(end), rng(seed), n(static_cast<int>(graph.size())), best(n), shared(exchange) {
        best_color.resize(n);
        std::iota(best_color.begin(), best_color.end(), 0);
    }

    bool expired() const { return Clock::now() >= deadline; }

    void dsatur(int runs) {
        const int words = (n + 63) / 64;
        std::vector<uint64_t> seen(static_cast<size_t>(n) * words);
        std::vector<int> color(n), saturation(n), degree(n), tie(n);
        for (int run = 0; run < runs; ++run) {
            if (expired()) break;
            std::fill(seen.begin(), seen.end(), 0);
            std::fill(color.begin(), color.end(), -1);
            std::fill(saturation.begin(), saturation.end(), 0);
            for (int v = 0; v < n; ++v) {
                degree[v] = static_cast<int>(adj[v].size());
                tie[v] = run ? static_cast<int>(rng() >> 1) : -v;
            }
            int colors = 0;
            for (int step = 0; step < n; ++step) {
                if ((step & 63) == 0 && expired()) return;
                int v = -1;
                for (int u = 0; u < n; ++u) if (color[u] < 0) {
                    if (v < 0 || saturation[u] > saturation[v] ||
                        (saturation[u] == saturation[v] && degree[u] > degree[v]) ||
                        (saturation[u] == saturation[v] && degree[u] == degree[v] && tie[u] > tie[v])) v = u;
                }
                int c = 0;
                const size_t offset = static_cast<size_t>(v) * words;
                while (c < colors && (seen[offset + (c >> 6)] & (uint64_t{1} << (c & 63)))) ++c;
                if (c == colors) ++colors;
                color[v] = c;
                for (int u : adj[v]) if (color[u] < 0) {
                    --degree[u];
                    uint64_t& word = seen[static_cast<size_t>(u) * words + (c >> 6)];
                    const uint64_t bit = uint64_t{1} << (c & 63);
                    if (!(word & bit)) {
                        word |= bit;
                        ++saturation[u];
                    }
                }
            }
            if (colors < best) {
                best = colors;
                best_color = color;
                if (shared) shared->publish(best, best_color);
            }
        }
    }

    // A smaller palette invalidates all parents and tabu moves for the old k.
    bool migrate() {
        if (!shared || !shared->adopt(best, best_color)) return false;
        best = 1 + *std::max_element(best_color.begin(), best_color.end());
        elite.clear();
        elite_score.clear();
        return true;
    }

    void accept(std::vector<int>& color, int k) {
        // A successful repair may leave one or more color classes empty.
        std::vector<int> labels(k, -1);
        best = 0;
        for (int c : color) labels[c] = 0;
        for (auto& label : labels) if (label == 0) label = best++;
        for (int& c : color) c = labels[c];
        best_color.swap(color);
        if (shared) shared->publish(best, best_color);
        elite.clear();
        elite_score.clear();
    }

    // Keep every colored class independent. Inserting one uncolored vertex
    // ejects all of its neighbors of that color, which then become candidates.
    void partial_repair(int k, std::vector<int>& color, std::vector<int>& pending,
                        std::vector<int>& count, std::vector<int>& tabu) {
        int record = static_cast<int>(pending.size()), last_gain = 0;
        for (int step = 1; !expired() && step - last_gain < 10 * n; ++step) {
            if ((step & 511) == 0 && migrate()) return;
            int least = n + 1, index = -1, choice = -1;
            unsigned ties = 0;
            const int size = static_cast<int>(pending.size());
            for (int i = 0; i < size; ++i) {
                const auto row = static_cast<size_t>(pending[i]) * k;
                for (int c = 0; c < k; ++c) {
                    int cost = count[row + c];
                    if (cost > least || (tabu[row + c] > step && size - 1 + cost >= record)) continue;
                    if (cost < least) ties = 0;
                    if (rng() % ++ties == 0) {
                        least = cost;
                        choice = c;
                        index = i;
                    }
                }
            }
            if (index < 0) return;
            int v = pending[index];
            pending[index] = pending.back();
            pending.pop_back();
            color[v] = choice;
            for (int u : adj[v]) {
                const auto pos = static_cast<size_t>(u) * k + choice;
                ++count[pos];
                if (color[u] != choice) continue;
                color[u] = -1;
                pending.push_back(u);
                tabu[pos] = step + 1 + rng() % 10 + size * 3 / 5;
                for (int w : adj[u]) --count[static_cast<size_t>(w) * k + choice];
            }
            if (pending.empty()) {
                accept(color, k);
                return;
            }
            if (static_cast<int>(pending.size()) < record) {
                record = static_cast<int>(pending.size());
                last_gain = step;
            }
        }
    }

    // The partial coloring must still be proper. If only one neighbor blocks
    // color a, interchange a and b on its component unless a b-neighbor of v
    // would become a new blocker. Failed attempts leave the coloring intact.
    bool insert_chain(int v, int k, std::vector<int>& color, std::vector<int>& count) {
        const auto row = static_cast<size_t>(v) * k;
        auto assign = [&](int u, int c) {
            for (int w : adj[u]) {
                const auto pos = static_cast<size_t>(w) * k;
                if (color[u] >= 0) --count[pos + color[u]];
                ++count[pos + c];
            }
            color[u] = c;
        };
        int a = -1, ties = 0;
        for (int c = 0; c < k; ++c) {
            if (count[row + c] == 0) {
                assign(v, c);
                return true;
            }
            if (count[row + c] == 1 && rng() % ++ties == 0) a = c;
        }
        if (a < 0) return false;
        int blocker = -1;
        for (int u : adj[v]) if (color[u] == a) blocker = u;
        std::vector<int> seen(n, -1), chain;
        const int start = rng() % k;
        for (int j = 0; j < std::min(12, k) && !expired(); ++j) {
            const int b = (start + j) % k;
            if (a == b) continue;
            chain.assign(1, blocker);
            seen[blocker] = b;
            bool safe = true;
            for (size_t i = 0; safe && i < chain.size(); ++i) {
                for (int u : adj[chain[i]]) {
                    if (seen[u] == b || (color[u] != a && color[u] != b)) continue;
                    if (chain.size() == 64 || (color[u] == b &&
                            std::binary_search(adj[v].begin(), adj[v].end(), u))) {
                        safe = false;
                        break;
                    }
                    seen[u] = b;
                    chain.push_back(u);
                }
            }
            if (safe) {
                for (int u : chain) assign(u, color[u] == a ? b : a);
                assign(v, a);
                return true;
            }
        }
        return false;
    }

    void improve(unsigned profile, bool long_search) {
        if (best <= 2 || expired()) return;
        int restart = 0;
        const bool chains = long_search && profile % 4 != 0;
        int jump = !long_search && profile % 4 == 1 ? std::max(1, best / 12) : 1;
        while (!expired() && best > 2) {
            if (migrate()) {
                restart = 0;
                if (best <= 2) break;
            }
            jump = std::min(jump, best - 2);
            const int k = best - jump;
            std::vector<int> sizes(best);
            for (int c : best_color) ++sizes[c];
            std::vector<int> classes(best);
            std::iota(classes.begin(), classes.end(), 0);
            if (chains && restart > 0) std::shuffle(classes.begin(), classes.end(), rng);
            std::sort(classes.begin(), classes.end(), [&](int a, int b) { return sizes[a] < sizes[b]; });
            const int removed = classes[restart % std::min(best, chains ? 12 : 4)];
            std::vector<int> color(n), count(static_cast<size_t>(n) * k),
                incident(n), tabu(static_cast<size_t>(n) * k);
            std::vector<int> displaced;
            const bool crossover = elite.size() >= 2 && restart % 3 != 0;
            if (jump > 1) {
                std::vector<int> remap(best, -1);
                for (int i = 0; i < k; ++i) remap[classes[jump + i]] = i;
                for (int v = 0; v < n; ++v) {
                    color[v] = remap[best_color[v]];
                    if (color[v] < 0) displaced.push_back(v);
                }
            } else if (crossover) {
                std::fill(color.begin(), color.end(), -1);
                int first = static_cast<int>(rng() % elite.size());
                int second = static_cast<int>(rng() % (elite.size() - 1));
                if (second >= first) ++second;
                for (int c = 0; c < k; ++c) {
                    const auto& parent = elite[c & 1 ? second : first];
                    std::vector<int> class_count(k);
                    for (int v = 0; v < n; ++v) if (color[v] < 0) ++class_count[parent[v]];
                    int source = static_cast<int>(std::max_element(class_count.begin(), class_count.end()) - class_count.begin());
                    for (int v = 0; v < n; ++v) if (color[v] < 0 && parent[v] == source) color[v] = c;
                }
                for (int v = 0; v < n; ++v) if (color[v] < 0) displaced.push_back(v);
            } else {
                for (int v = 0; v < n; ++v) {
                    int c = best_color[v];
                    if (c == removed) {
                        color[v] = -1;
                        displaced.push_back(v);
                    } else color[v] = c - (c > removed);
                }
            }
            std::shuffle(displaced.begin(), displaced.end(), rng);
            for (int v = 0; v < n; ++v) {
                auto* row = count.data() + static_cast<size_t>(v) * k;
                for (int u : adj[v]) if (color[u] >= 0) ++row[color[u]];
            }
            if (chains && !crossover) {
                size_t pending = 0;
                for (int v : displaced)
                    if (!insert_chain(v, k, color, count)) displaced[pending++] = v;
                displaced.resize(pending);
                if (displaced.empty()) {
                    accept(color, k);
                    restart = 0;
                    continue;
                }
            }
            if (profile % 4 == 2) {
                partial_repair(k, color, displaced, count, tabu);
                restart = best > k ? restart + 1 : 0;
                continue;
            }
            for (int v : displaced) {
                int choice = 0;
                for (int c = 1; c < k; ++c) {
                    int current = count[static_cast<size_t>(v) * k + c];
                    int selected = count[static_cast<size_t>(v) * k + choice];
                    if (current < selected || (current == selected && (rng() & 1))) choice = c;
                }
                color[v] = choice;
                for (int u : adj[v]) ++count[static_cast<size_t>(u) * k + choice];
            }
            int conflicts = 0;
            for (int v = 0; v < n; ++v) {
                incident[v] = count[static_cast<size_t>(v) * k + color[v]];
                conflicts += incident[v];
            }
            conflicts /= 2;
            int record = conflicts;
            std::vector<int> record_color = color;
            std::vector<int> active, position(n, -1);
            auto update_active = [&](int v) {
                if (incident[v] && position[v] < 0) {
                    position[v] = static_cast<int>(active.size());
                    active.push_back(v);
                } else if (!incident[v] && position[v] >= 0) {
                    int index = position[v];
                    int last = active.back();
                    active[index] = last;
                    position[last] = index;
                    active.pop_back();
                    position[v] = -1;
                }
            };
            for (int v = 0; v < n; ++v) update_active(v);
            int last_improvement = 0;
            const int stagnation = jump > 1 ? std::max(200, n / 2) : std::max(3000, 30 * n);
            for (int iter = 1; !expired() && iter - last_improvement < stagnation; ++iter) {
                if (conflicts == 0) {
                    accept(color, k);
                    restart = 0;
                    break;
                }
                if (shared && (iter & 511) == 0 && migrate()) {
                    restart = 0;
                    break;
                }
                int move_v = -1, move_c = -1, move_delta = n + 1;
                unsigned ties = 0;
                const bool sample = active.size() > 96 && iter % 16 != 0;
                const int visits = sample ? 96 : static_cast<int>(active.size());
                for (int i = 0; i < visits; ++i) {
                    const int v = sample ? active[rng() % active.size()] : active[i];
                    const size_t offset = static_cast<size_t>(v) * k;
                    for (int c = 0; c < k; ++c) {
                        const int delta = count[offset + c] - incident[v];
                        if (delta > move_delta || c == color[v]) continue;
                        if (tabu[offset + c] > iter && conflicts + delta >= record) continue;
                        if (delta < move_delta) ties = 0;
                        if (rng() % ++ties == 0) {
                            move_v = v;
                            move_c = c;
                            move_delta = delta;
                        }
                    }
                }
                // Every move can be tabu near the end of a search.
                if (move_v < 0) {
                    if (!active.empty()) {
                        move_v = active[rng() % active.size()];
                        move_c = (color[move_v] + 1 + static_cast<int>(rng() % (k - 1))) % k;
                        move_delta = count[static_cast<size_t>(move_v) * k + move_c] - incident[move_v];
                    }
                }
                if (move_v < 0) break;
                const int old = color[move_v];
                color[move_v] = move_c;
                conflicts += move_delta;
                incident[move_v] = count[static_cast<size_t>(move_v) * k + move_c];
                for (int u : adj[move_v]) {
                    --count[static_cast<size_t>(u) * k + old];
                    ++count[static_cast<size_t>(u) * k + move_c];
                    if (color[u] != move_c && color[u] != old) continue;
                    incident[u] += (color[u] == move_c) - (color[u] == old);
                    update_active(u);
                }
                update_active(move_v);
                if (conflicts == 0) {
                    accept(color, k);
                    restart = 0;
                    break;
                }
                tabu[static_cast<size_t>(move_v) * k + old] = iter + 1 + static_cast<int>(rng() % 10) + conflicts * 3 / 5;
                if (conflicts < record) {
                    record = conflicts;
                    record_color = color;
                    last_improvement = iter;
                }
            }
            if (jump > 1) {
                if (best > k) jump /= 2;
            } else if (best > k) {
                bool duplicate = false;
                for (const auto& member : elite) if (member == record_color) duplicate = true;
                if (!duplicate) {
                    if (elite.size() < 6) {
                        elite.push_back(std::move(record_color));
                        elite_score.push_back(record);
                    } else {
                        int worst = static_cast<int>(std::max_element(elite_score.begin(), elite_score.end()) - elite_score.begin());
                        if (record < elite_score[worst] || rng() % 5 == 0) {
                            elite[worst] = std::move(record_color);
                            elite_score[worst] = record;
                        }
                    }
                }
                ++restart;
            }
        }
    }
};

static int solve(Options opts, Clock::time_point deadline) {
    std::ifstream input(opts.path);
    if (!input) { std::cerr << "cannot open graph\n"; return 2; }
    std::string kind;
    int n = -1, m = 0;
    std::vector<std::vector<int>> graph;
    while (input >> kind) {
        if (kind == "c") { std::string rest; std::getline(input, rest); }
        else if (kind == "p") {
            std::string format;
            if (n != -1 || !(input >> format >> n >> m)) return 2;
            if (format != "edge" || n < 0 || m < 0) { std::cerr << "invalid graph header\n"; return 2; }
            graph.resize(n);
        } else if (kind == "e") {
            int a, b;
            input >> a >> b;
            if (!input || n < 0 || a < 1 || b < 1 || a > n || b > n || a == b) {
                std::cerr << "invalid edge\n"; return 2;
            }
            --a; --b;
            graph[a].push_back(b);
            graph[b].push_back(a);
        } else { std::cerr << "invalid DIMACS line\n"; return 2; }
    }
    if (n < 0) { std::cerr << "missing graph header\n"; return 2; }
    for (auto& neighbors : graph) {
        std::sort(neighbors.begin(), neighbors.end());
        neighbors.erase(std::unique(neighbors.begin(), neighbors.end()), neighbors.end());
    }
    bool short_start = false;
    const bool long_search = opts.long_search();
    if (opts.mode == Mode::Auto) {
        GraphProfile stats(n, [&](int v) { return graph[v].size(); });
        // Partial repair touches the neighbors of every ejected vertex.
        // Favor it on sparse graphs, and keep a short start for large inputs.
        short_start = !long_search && n >= 1000;
        const bool mix = short_start || (stats.density < 0.1 && stats.degree_cv < 0.5);
        if (!long_search) opts.mode = mix ? Mode::Adaptive : Mode::Independent;
        stats.report(long_search ? "chain-repair" : mix ? "mixed-coloring" : "tabu");
    }
    auto result = portfolio(opts, true, [&](std::uint64_t seed, Exchange* shared, unsigned profile) {
        if ((short_start || long_search) && opts.threads == 1) profile = 1;
        Coloring solver(graph, deadline, seed, shared);
        solver.dsatur(!long_search && profile % 4 == 1 ? 2 : std::min(12, std::max(2, 12000 / std::max(1, n))));
        solver.improve(profile, long_search);
        return Solution{solver.best, std::move(solver.best_color)};
    });
    std::cout << "{\"status\":\"heuristic\",\"value\":" << result.value << ",\"colors\":[";
    for (int v = 0; v < n; ++v) {
        if (v) std::cout << ',';
        std::cout << result.witness[v];
    }
    std::cout << "]}\n";
    return 0;
}

int main(int argc, char** argv) {
    return solver_main(argc, argv, "ColorBee (graph coloring heuristic)", "colorbee", Mode::Independent, solve);
}
