#include "heuristic/approx_algo.h"

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <functional>
#include <queue>
#include <random>
#include <unordered_set>
#include <vector>

#include "tree/induced.h"

namespace {

using Clock = std::chrono::steady_clock;

struct Candidate {
    int score = 0;
    Leaf a = -1;
    Leaf b = -1;
};

struct CandidateGreater {
    bool operator()(const Candidate& x, const Candidate& y) const {
        return x.score > y.score;
    }
};

using CandidateQueue =
    std::priority_queue<Candidate, std::vector<Candidate>, CandidateGreater>;

int leaf_distance(const Tree& tree, Leaf leaf_a, Leaf leaf_b) {
    NodeId a = tree.leaf_node[leaf_a];
    NodeId b = tree.leaf_node[leaf_b];
    NodeId lca = tree.lca(a, b);
    return tree.depth[a] + tree.depth[b] - 2 * tree.depth[lca];
}

int merge_score(Leaf a, Leaf b, const Tree& t1, const Tree& t2,
                std::mt19937& rng, int jitter) {
    int score = std::max(leaf_distance(t1, a, b), leaf_distance(t2, a, b));
    if (jitter > 0) {
        score += static_cast<int>(rng() % static_cast<unsigned>(jitter));
    }
    return score;
}

bool paths_allowed(const Tree& tree, const std::vector<CompId>& owner,
                   const std::vector<Leaf>& leaves, NodeId root,
                   CompId allowed_a, CompId allowed_b) {
    for (Leaf leaf : leaves) {
        NodeId v = tree.leaf_node[leaf];
        while (v >= 0 && v != root) {
            CompId used_by = owner[v];
            if (used_by != -1 && used_by != allowed_a && used_by != allowed_b) {
                return false;
            }
            v = tree.parent[v];
        }
    }
    return true;
}

void mark_paths(const Tree& tree, std::vector<CompId>& owner,
                const std::vector<Leaf>& leaves, NodeId root, CompId id) {
    for (Leaf leaf : leaves) {
        NodeId v = tree.leaf_node[leaf];
        while (v >= 0 && v != root) {
            owner[v] = id;
            v = tree.parent[v];
        }
    }
}

bool component_topology_valid(const std::vector<Leaf>& leaves, const Tree& t1,
                              const Tree& t2) {
    InducedInfo i1 = compute_induced(t1, leaves);
    InducedInfo i2 = compute_induced(t2, leaves);
    return !i1.signature.empty() && i1.signature == i2.signature;
}

CompId try_merge(Forest& forest, const Tree& t1, const Tree& t2, CompId a,
                 CompId b) {
    if (a < 0 || b < 0 || a == b) return -1;
    if (a >= static_cast<CompId>(forest.comps.size()) ||
        b >= static_cast<CompId>(forest.comps.size())) {
        return -1;
    }
    if (!forest.comps[a].active || !forest.comps[b].active) return -1;

    std::vector<Leaf> merged = forest.comps[a].leaves;
    merged.insert(merged.end(), forest.comps[b].leaves.begin(),
                  forest.comps[b].leaves.end());
    std::sort(merged.begin(), merged.end());
    merged.erase(std::unique(merged.begin(), merged.end()), merged.end());

    NodeId lca1 = t1.lca_leaves(merged);
    NodeId lca2 = t2.lca_leaves(merged);
    if (lca1 < 0 || lca2 < 0) return -1;
    if (!component_topology_valid(merged, t1, t2)) return -1;
    if (!paths_allowed(t1, forest.owner1, merged, lca1, a, b)) return -1;
    if (!paths_allowed(t2, forest.owner2, merged, lca2, a, b)) return -1;

    Component component;
    component.leaves = std::move(merged);
    component.repr = forest.comps[a].repr;
    component.active = true;
    component.root1 = lca1;
    component.root2 = lca2;

    forest.comps[a].active = false;
    forest.comps[b].active = false;
    CompId id = static_cast<CompId>(forest.comps.size());
    forest.comps.push_back(std::move(component));
    for (Leaf leaf : forest.comps[id].leaves) forest.leaf_comp[leaf] = id;
    --forest.active_count;

    mark_paths(t1, forest.owner1, forest.comps[id].leaves, lca1, id);
    mark_paths(t2, forest.owner2, forest.comps[id].leaves, lca2, id);
    return id;
}

std::vector<CompId> local_components(const Tree& tree, const Forest& forest,
                                     NodeId root, int limit) {
    std::vector<CompId> result;
    std::function<void(NodeId)> dfs = [&](NodeId v) {
        if (static_cast<int>(result.size()) >= limit) return;
        if (tree.is_leaf(v)) {
            Leaf leaf = tree.label[v];
            CompId id = forest.leaf_comp[leaf];
            if (id >= 0 && forest.comps[id].active &&
                std::find(result.begin(), result.end(), id) == result.end()) {
                result.push_back(id);
            }
            return;
        }
        if (tree.left[v] != -1) dfs(tree.left[v]);
        if (tree.right[v] != -1) dfs(tree.right[v]);
    };
    dfs(root);
    return result;
}

void push_candidate(CandidateQueue& queue, std::unordered_set<uint64_t>& seen,
                    const Forest& forest, const Tree& t1, const Tree& t2,
                    CompId a, CompId b, std::mt19937& rng, int jitter) {
    if (a < 0 || b < 0 || a == b) return;
    if (!forest.comps[a].active || !forest.comps[b].active) return;
    Leaf ra = forest.comps[a].repr;
    Leaf rb = forest.comps[b].repr;
    Leaf lo = std::min(ra, rb);
    Leaf hi = std::max(ra, rb);
    uint64_t key =
        (static_cast<uint64_t>(static_cast<unsigned>(lo)) << 32) |
        static_cast<unsigned>(hi);
    if (!seen.insert(key).second) return;
    queue.push({merge_score(ra, rb, t1, t2, rng, jitter), ra, rb});
}

void seed_candidates(CandidateQueue& queue, std::unordered_set<uint64_t>& seen,
                     const Forest& forest, const Tree& t1, const Tree& t2,
                     std::mt19937& rng, int jitter) {
    const int window = 24;
    for (const Tree* tree : {&t1, &t2}) {
        for (NodeId v = 0; v < tree->node_count(); ++v) {
            if (tree->is_leaf(v)) continue;
            std::vector<CompId> ids = local_components(*tree, forest, v, window);
            for (size_t i = 0; i < ids.size(); ++i) {
                for (size_t j = i + 1; j < ids.size(); ++j) {
                    push_candidate(queue, seen, forest, t1, t2, ids[i], ids[j],
                                   rng, jitter);
                }
            }
        }
    }

    if (t1.n >= 2) {
        std::uniform_int_distribution<int> dist(1, t1.n);
        int trials = t1.n * 2;
        for (int trial = 0; trial < trials; ++trial) {
            Leaf a = dist(rng);
            Leaf b = dist(rng);
            if (a == b) continue;
            push_candidate(queue, seen, forest, t1, t2, forest.leaf_comp[a],
                           forest.leaf_comp[b], rng, jitter);
        }
    }
}

void push_neighbors(CandidateQueue& queue, std::unordered_set<uint64_t>& seen,
                    const Forest& forest, const Tree& t1, const Tree& t2,
                    CompId id, std::mt19937& rng, int jitter) {
    if (id < 0 || !forest.comps[id].active) return;
    const int window = 24;
    for (const Tree* tree : {&t1, &t2}) {
        std::unordered_set<NodeId> touched;
        for (Leaf leaf : forest.comps[id].leaves) {
            NodeId v = tree->leaf_node[leaf];
            while (v >= 0) {
                if (touched.insert(v).second) {
                    std::vector<CompId> ids =
                        local_components(*tree, forest, v, window);
                    for (CompId other : ids) {
                        push_candidate(queue, seen, forest, t1, t2, id, other,
                                       rng, jitter);
                    }
                }
                v = tree->parent[v];
            }
        }
    }
}

}  // namespace

Forest run_approx_algorithm(const Instance& instance, double max_seconds) {
    Forest forest = make_singleton_forest(instance.n);
    if (!rebuild_forest_data(forest, instance.t1, instance.t2)) return forest;

    std::mt19937 rng(1);
    const int jitter = 0;
    CandidateQueue queue;
    std::unordered_set<uint64_t> seen;
    seen.reserve(static_cast<size_t>(instance.n) * 8);
    seed_candidates(queue, seen, forest, instance.t1, instance.t2, rng, jitter);

    const int max_checks = std::max(10000, instance.n * 80);
    int checks = 0;
    const Clock::time_point deadline =
        Clock::now() + std::chrono::duration_cast<Clock::duration>(
                           std::chrono::duration<double>(max_seconds));

    while (!queue.empty() && Clock::now() < deadline && checks < max_checks) {
        Candidate candidate = queue.top();
        queue.pop();
        CompId a = forest.leaf_comp[candidate.a];
        CompId b = forest.leaf_comp[candidate.b];
        if (a < 0 || b < 0 || a == b) continue;
        if (!forest.comps[a].active || !forest.comps[b].active) continue;
        ++checks;
        CompId merged = try_merge(forest, instance.t1, instance.t2, a, b);
        if (merged >= 0) {
            push_neighbors(queue, seen, forest, instance.t1, instance.t2,
                           merged, rng, jitter);
        }
    }

    return forest;
}
