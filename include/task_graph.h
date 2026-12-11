#pragma once

#include "csr.h"

#include <vector>


using NodeID = uint32_t;
using NodeLists = std::vector<std::vector<NodeID>>;

/** 
 * @brief directed task dependency graph representation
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
 * @brief constructs a row dependency graph from a lower-triangular matrix
 * @param[in] L         lower-triangular matrix
 * @return TaskGraph object
 */
TaskGraph build_task_graph(const CSRMatrix& L);

/** 
 * @brief flattens nested node lists into contiguous storage
 * @param[in] lists     nested node lists
 * @param[in] ptr       offsets into flattened node array
 * @param[in] data      flattened node array
 * @return 
 */
void flatten_lists(
    const NodeLists& lists,
    std::vector<uint32_t>& ptr,
    std::vector<uint32_t>& data
);
