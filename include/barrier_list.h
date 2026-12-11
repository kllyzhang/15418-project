#pragma once

#include "csr.h"


/** 
 * @brief barrier-list parallelism schedule representation
 */
struct BarrierListSchedule {
    uint32_t num_threads = 0;
    std::vector<uint32_t> ptr, rows;
    std::size_t num_steps() const { 
        return num_threads ? (ptr.size() - 1) / num_threads : 0; }
};


/** 
 * @brief constructs barrier-list schedule using priority-based task assignment
 * @param[in] L                 lower-triangular matrix
 * @param[in] num_threads       number of threads
 * @return BarrierListSchedule object
 */
BarrierListSchedule build_barrier_list_schedule(
    const CSRMatrix& L, 
    uint32_t num_threads
);


/** 
 * @brief 
 */
void solve_barrier_list(
    const CSRMatrix& L, 
    const std::vector<double>& b, 
    std::vector<double>& x, 
    const BarrierListSchedule& schedule
);
