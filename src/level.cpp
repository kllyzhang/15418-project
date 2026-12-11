#include "level.h"

#include <algorithm>
#include <iostream>
#include <omp.h>


LevelSchedule build_level_schedule(const CSRMatrix& L) {
    std::vector<uint32_t> levels(L.n, 0);
    uint32_t max_level = 0;

    for (uint32_t i = 0; i < L.n; i++) {
        for (uint32_t j = L.row_ptr[i]; j < L.row_ptr[i + 1] - 1; j++) {
            levels[i] = std::max(levels[i], levels[L.col_idx[j]] + 1);
        }
        max_level = std::max(max_level, levels[i]);
    }

    LevelSchedule schedule;
    schedule.level_ptr.assign(max_level + 2, 0);
    schedule.rows.resize(L.n);

    for (uint32_t i = 0; i < L.n; i++) {
        schedule.level_ptr[levels[i] + 1]++;
    }
    for (uint32_t i = 1; i < schedule.level_ptr.size(); i++) {
        schedule.level_ptr[i] += schedule.level_ptr[i - 1];
    }

    std::vector<uint32_t> offsets = schedule.level_ptr;

    for (uint32_t i = 0; i < L.n; i++) {
        uint32_t level = levels[i];
        schedule.rows[offsets[level]++] = i;
    }
    
    return schedule;
}


void solve_level(
        const CSRMatrix& L,
        const std::vector<double>& b,
        std::vector<double>& x,
        const LevelSchedule& schedule) {
    x.resize(L.n);

    #pragma omp parallel
    {
    
    for (std::size_t level = 0; level < schedule.num_levels(); level++) {
        const uint32_t level_start = schedule.level_ptr[level];
        const uint32_t level_end = schedule.level_ptr[level + 1];

        #pragma omp for schedule(static)
        for (uint32_t k = level_start; k < level_end; k++) {
            uint32_t row = schedule.rows[k];
            x[row] = solve_row(L, row, b.data(), x.data());
        }
    }

    }
}


SuperTasks build_supertasks(
        const CSRMatrix& L, 
        const LevelSchedule& levels, 
        uint32_t num_threads) {
    if (!num_threads || num_threads > INT32_MAX) {
        throw std::invalid_argument("Invalid thread count");
    }

    SuperTasks super_tasks;
    super_tasks.num_threads = num_threads; 
    super_tasks.num_levels = levels.num_levels();
    super_tasks.thread_tasks.resize(num_threads); 
    super_tasks.row_to_task.resize(L.n, NO_TASK);
    super_tasks.level_thread_task.assign(
        std::size_t(super_tasks.num_levels) * num_threads, 
        NO_TASK
    );

    for (uint32_t level = 0; level < super_tasks.num_levels; level++) {
        auto pos = levels.level_ptr[level];
        auto end = levels.level_ptr[level + 1];

        uint64_t remaining = 0;

        for (auto k = pos; k < end; k++) {
            remaining += row_work(L, levels.rows[k]);
        }

        for (uint32_t thread = 0; thread < num_threads && pos < end; thread++) {
            auto target = (remaining + num_threads - thread - 1) / (num_threads - thread);
            uint32_t id = super_tasks.rows.size();
            
            super_tasks.rows.emplace_back(); 
            super_tasks.owner.push_back(thread); 
            super_tasks.thread_tasks[thread].push_back(id);
            super_tasks.level_thread_task[std::size_t(level) * num_threads + thread] = id;
            
            uint64_t work = 0;

            do {
                auto row = levels.rows[pos++]; 
                super_tasks.rows[id].push_back(row); 
                super_tasks.row_to_task[row] = id;
                work += row_work(L, row);
            } while (pos < end && (thread + 1 == num_threads || (work < target && end - pos > num_threads - thread - 1)));
            
            remaining -= work;
        }
    }
    
    return super_tasks;
}


void solve_level_weighted(
        const CSRMatrix& L, 
        const std::vector<double>& b, 
        std::vector<double>& x, 
        const SuperTasks& schedule) {
    x.resize(L.n);
    bool valid = false;

    #pragma omp parallel num_threads(schedule.num_threads)
    {

    #pragma omp single
    valid = static_cast<uint32_t>(omp_get_num_threads()) == schedule.num_threads;

    if (valid) {
        auto thread = omp_get_thread_num();
        for (uint32_t level = 0; level < schedule.num_levels; level++) {
            auto task = schedule.task_at(level, thread);

            if (task != NO_TASK) {
                for (auto row : schedule.rows[task]) {
                    x[row] = solve_row(L, row, b.data(), x.data());
                }
            }

            #pragma omp barrier
        }
    }

    }

    if (!valid) {
        throw std::runtime_error("Incorrect OpenMP team size");
    }
}

