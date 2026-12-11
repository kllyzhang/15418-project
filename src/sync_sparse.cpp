#include "sync_sparse.h"
#include "task_graph.h"

#include <algorithm>
#include <atomic>
#include <memory>
#include <stdexcept>
#include <omp.h>


SyncSparseSchedule build_sync_sparse_schedule(
        const CSRMatrix& L, 
        const SuperTasks& schedule, 
        bool sparsify) {
    TaskGraph graph(schedule.rows.size());

    for (uint32_t r = 0; r < L.n; r++) {    
        for (auto k = L.row_ptr[r]; k + 1 < L.row_ptr[r + 1]; k++) {
            auto a = schedule.row_to_task[L.col_idx[k]];
            auto b = schedule.row_to_task[r];

            if (schedule.owner[a] != schedule.owner[b]) {
                graph.add_edge(a, b);
            }
        }
    }

    graph.deduplicate();
    NodeLists deps = graph.parents;

    if (sparsify) {
        for (const auto& tasks : schedule.thread_tasks) {
            for (std::size_t i = 1; i < tasks.size(); i++) {
                graph.add_edge(tasks[i - 1], tasks[i]);
            }

            std::vector<unsigned char> mark(graph.size(), 0);

            for (uint32_t a = 0; a < graph.size(); a++) {
                for (auto b : graph.children[a]) {
                    mark[b] = 1;
                }

                for (auto b : graph.children[a]) {
                    if (schedule.owner[a] == schedule.owner[b]) {
                        continue;
                    }

                    bool redundant = false;
                    for (auto c : graph.parents[b]) {
                        if (mark[c]) { 
                            redundant = true; 
                            break; 
                        }
                    }
                    if (redundant) {
                        auto& d = deps[b];
                        d.erase(std::remove(d.begin(), d.end(), a), d.end());
                    }
                }

                for (auto b : graph.children[a]) {
                    mark[b] = 0;
                }
            }
        }
    }

    SyncSparseSchedule sync_schedule; 
    sync_schedule.num_threads = schedule.num_threads;

    flatten_lists(
        schedule.thread_tasks, 
        sync_schedule.thread_ptr, 
        sync_schedule.thread_tasks
    );
    flatten_lists(
        schedule.rows, 
        sync_schedule.task_ptr, 
        sync_schedule.rows
    );
    flatten_lists(
        deps, 
        sync_schedule.sync_ptr, 
        sync_schedule.sync_deps
    );

    return sync_schedule;
}


void solve_sync_sparse(
        const CSRMatrix& L,
        const std::vector<double>& b,
        std::vector<double>& x, 
        const SyncSparseSchedule& schedule) {
    x.resize(L.n);
    auto n = schedule.task_ptr.size() - 1;
    auto done = std::make_unique<std::atomic<bool>[]>(n);
    bool valid = false;

    for (std::size_t i = 0; i < n; i++) {
        done[i].store(false, std::memory_order_relaxed);
    }

    #pragma omp parallel num_threads(schedule.num_threads)
    {

    #pragma omp single
    valid = static_cast<uint32_t>(omp_get_num_threads()) == schedule.num_threads;

    if (valid) {
        auto thread = omp_get_thread_num();
        for (auto k = schedule.thread_ptr[thread]; k < schedule.thread_ptr[thread + 1]; k++) {
            auto task = schedule.thread_tasks[k];

            for (auto j = schedule.sync_ptr[task]; j < schedule.sync_ptr[task + 1]; j++) {
                while (!done[schedule.sync_deps[j]].load(std::memory_order_acquire)) {}
            }
                
            for (auto j = schedule.task_ptr[task]; j < schedule.task_ptr[task + 1]; j++) {
                auto row = schedule.rows[j]; 
                x[row] = solve_row(L, row, b.data(), x.data());
            }

            done[task].store(true, std::memory_order_release);
        }
    }

    }

    if (!valid) {
        throw std::runtime_error("Incorrect OpenMP team size");
    }
}
