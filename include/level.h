#pragma once

#include "csr.h"

#include <cstdint>
#include <vector>


#define NO_TASK UINT32_MAX


/** 
 * @brief level-synchronous parallelism schedule representation
 */
struct LevelSchedule {
    std::vector<uint32_t> level_ptr;
    std::vector<uint32_t> rows;
    size_t num_levels() const {
        return level_ptr.size() - 1;}
};


/** 
 * @brief NNZ-weighted supertask schedule representation
 */
struct SuperTasks {
    uint32_t num_threads = 0, num_levels = 0;
    std::vector<std::vector<uint32_t>> rows, thread_tasks;
    std::vector<uint32_t> owner, row_to_task, level_thread_task;
    uint32_t task_at(uint32_t l, uint32_t t) const {
        return level_thread_task[std::size_t(l) * num_threads + t];
    }
};


/**
 * @brief construct level-synchronous parallelism schedule
 * @param[in] L         lower-triangular matrix
 * @return LevelSchedule object
 */
LevelSchedule build_level_schedule(const CSRMatrix& L);


/**
 * @brief level-synchronous parallel solve Lx = b for vector x
 * @param[in] L         lower-triangular matrix
 * @param[in] b         dense vector
 * @param[in] x         output vector
 * @param[in] schedule  parallelism schedule
 */
void solve_level(
    const CSRMatrix& L,
    const std::vector<double>& b,
    std::vector<double>& x,
    const LevelSchedule& schedule
);


/** 
 * @brief constructs NNZ-weighted supertasks within each level
 * @param[in] L             lower-triangular matrix
 * @param[in] schedule      parallelism schedule
 * @param[in] num_threads   number of threads
 * @return SuperTasks object
 */
SuperTasks build_supertasks(
    const CSRMatrix& L, 
    const LevelSchedule& schedule,
    uint32_t num_threads
);


/** 
 * @brief weighted level-synchronous parallel solve Lx = b for vector x
 * @param[in] L         lower-triangular matrix
 * @param[in] b         dense vector
 * @param[in] x         output vector
 * @param[in] schedule  parallelism schedule 
 */
void solve_level_weighted(
    const CSRMatrix& L, 
    const std::vector<double>& b, 
    std::vector<double>& x, 
    const SuperTasks& schedule
);

