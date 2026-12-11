#pragma once

#include "level.h"


/** 
 * @brief synchronization-sparsified parallelism schedule representation
 */
struct SyncSparseSchedule {
    uint32_t num_threads = 0;
    std::vector<uint32_t> thread_ptr, thread_tasks, task_ptr, rows, sync_ptr, sync_deps;
};


/**
 * @brief construct synchronization-sparsified parallelism schedule
 * @param[in] L         lower-triangular matrix
 * @param[in] schedule         
 * @param[in] sparsify  
 * @return SyncSparseSchedule object
 */
SyncSparseSchedule build_sync_sparse_schedule(
    const CSRMatrix& L, 
    const SuperTasks& schedule, 
    bool sparsify = true
);


/**
 * @brief synchronization-sparsified parallel solve Lx = b for vector x
 * @param[in] L         lower-triangular matrix
 * @param[in] b         dense vector
 * @param[in] x         output vector
 * @param[in] schedule  parallelism schedule
 */
void solve_sync_sparse(
    const CSRMatrix& L, 
    const std::vector<double>& b, 
    std::vector<double>& x, 
    const SyncSparseSchedule& schedule
);
