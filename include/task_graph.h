#pragma once

#include "csr.h"

#include <vector>


using NodeID = uint32_t;
using NodeLists = std::vector<std::vector<NodeID>>;

/** 
 * @brief 
 */
struct TaskGraph {
    NodeLists parents;
    NodeLists children;

    explicit TaskGraph(std::size_t n = 0)
        : parents(n), children(n) {}

    std::size_t size() const {
        return parents.size();
    }

    void add_edge(NodeID parent, NodeID child);
    void deduplicate();
};

/** 
 * @brief 
 * @param[in] L
 * @return
 */
TaskGraph build_task_graph(const CSRMatrix& L);

/** 
 * @brief 
 * @param[in] lists
 * @param[in] ptr
 * @param[in] data
 * @return 
 */
void flatten_lists(
    const NodeLists& lists,
    std::vector<uint32_t>& ptr,
    std::vector<uint32_t>& data
);
