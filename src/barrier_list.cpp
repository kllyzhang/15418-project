#include "barrier_list.h"
#include "task_graph.h"

#include <algorithm>
#include <queue>
#include <stdexcept>
#include <omp.h>


#define NO_THREAD UINT32_MAX
#define NO_EPOCH UINT32_MAX


BarrierListSchedule build_barrier_list_schedule(
        const CSRMatrix& L, 
        uint32_t num_threads) {
    if (!num_threads || num_threads > INT32_MAX) {
        throw std::invalid_argument("Invalid thread count");
    }

    auto graph = build_task_graph(L);
    std::vector<uint64_t> priority(L.n), work(num_threads);
    std::vector<uint32_t> pending(L.n), owner(L.n, NO_THREAD), epoch(L.n, NO_EPOCH);

    for (uint32_t r = L.n; r-- > 0; ) {
        uint64_t tail = 0; 

        for (auto c : graph.children[r]) {
            tail = std::max(tail, priority[c]);
        }

        priority[r] = row_work(L, r) + tail; 
        pending[r] = graph.parents[r].size();
    }

    using Item = std::pair<uint64_t, uint32_t>;
    std::priority_queue<Item> free;
    std::vector<std::priority_queue<Item>> local(num_threads);

    for (uint32_t r = 0; r < L.n; r++) {
        if (!pending[r]) {
            free.emplace(priority[r], r);
        }
    }

    NodeLists lists; 
    uint32_t count = 0, step = 0;
    std::vector<uint32_t> deferred;

    while (count < L.n) {
        NodeLists batch(num_threads); 
        std::fill(work.begin(), work.end(), 0);

        while (true) {
            uint32_t thread = NO_THREAD;

            for (uint32_t candidate_thread = 0; candidate_thread < num_threads; candidate_thread++) {
                if (!free.empty() || !local[candidate_thread].empty()) {
                    if (thread == NO_THREAD || work[candidate_thread] < work[thread]) {
                        thread = candidate_thread;
                    }
                }
            }

            if (thread == NO_THREAD) {
                break;
            }

            auto& queue = local[thread].empty() ? free : local[thread];
            auto row = queue.top().second; 
            queue.pop();

            batch[thread].push_back(row); 
            owner[row] = thread; 
            epoch[row] = step; 
            count++; 
            work[thread] += row_work(L, row);

            for (auto c : graph.children[row]) {
                if (--pending[c] == 0) {
                    uint32_t parent_thread = NO_THREAD; 
                    bool conflict = false;

                    for (auto a : graph.parents[c]) {
                        if (epoch[a] == step) {
                            if (parent_thread == NO_THREAD) {
                                parent_thread = owner[a]; 
                            } else if (parent_thread != owner[a]) {
                                conflict = true;
                            }
                        }
                    }

                    if (conflict) {
                        deferred.push_back(c);
                    } else if (parent_thread == NO_THREAD) {
                        free.emplace(priority[c], c);
                    } else {
                        local[parent_thread].emplace(priority[c], c);
                    }
                }
            }
        }

        bool progress = false; 

        for (auto& b : batch) { 
            progress |= !b.empty(); 
            lists.push_back(std::move(b)); 
        }

        if (!progress) {
            throw std::runtime_error("Invalid dependency graph");
        }

        for (auto r : deferred) {
            free.emplace(priority[r], r);
        }

        deferred.clear(); 
        step++;
    }

    BarrierListSchedule barrier_schedule; 
    barrier_schedule.num_threads = num_threads; 
    
    flatten_lists(lists, barrier_schedule.ptr, barrier_schedule.rows); 
    
    return barrier_schedule;
}


void solve_barrier_list(
        const CSRMatrix& L,
        const std::vector<double>& b,
        std::vector<double>& x,
        const BarrierListSchedule& schedule) {
    x.resize(L.n); 
    bool valid = false;

    #pragma omp parallel num_threads(schedule.num_threads)
    {

    #pragma omp single
    valid = static_cast<uint32_t>(omp_get_num_threads()) == schedule.num_threads;

    if (valid) {
        for (std::size_t step = 0; step < schedule.num_steps(); step++) {
            auto i = step * schedule.num_threads + omp_get_thread_num();

            for (auto k = schedule.ptr[i]; k < schedule.ptr[i + 1]; k++) { 
                auto row = schedule.rows[k]; 
                x[row] = solve_row(L, row, b.data(), x.data()); 
            }

            #pragma omp barrier
        }
    }

    }

    if (!valid) {
        throw std::runtime_error("Incorrect OpenMP team size");
    }
}
