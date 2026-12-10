#include "task_graph.h"

#include <algorithm>
#include <limits>
#include <stdexcept>


void TaskGraph::add_edge(NodeID parent, NodeID child) {
    children[parent].push_back(child);
    parents[child].push_back(parent);
}


void TaskGraph::deduplicate() {
    auto dedup = [](NodeLists& lists) {
        for (auto& list : lists) {
            std::sort(list.begin(), list.end());
            list.erase(std::unique(list.begin(), list.end()), list.end());
        }
    };

    dedup(parents);
    dedup(children);
}


TaskGraph build_task_graph(const CSRMatrix& L) {
    TaskGraph graph(L.n);

    for (uint32_t r = 0; r < L.n; r++) {
        for (uint32_t k = L.row_ptr[r]; k + 1 < L.row_ptr[r + 1]; k++) {
            graph.add_edge(L.col_idx[k], r);
        }
    }

    graph.deduplicate();

    return graph;
}


void flatten_lists(
        const NodeLists& lists,
        std::vector<uint32_t>& ptr,
        std::vector<uint32_t>& data) {
    std::size_t total = 0;
    for (const auto& list : lists) {
        total += list.size();
    }

    if (total > std::numeric_limits<uint32_t>::max()) {
        throw std::overflow_error("Schedule too large");
    }
        
    ptr.clear();
    data.clear();

    ptr.reserve(lists.size() + 1);
    ptr.push_back(0);
    
    data.reserve(total);

    for (const auto& list : lists) {
        data.insert(data.end(), list.begin(), list.end());
        ptr.push_back(static_cast<uint32_t>(data.size()));
    }
}
