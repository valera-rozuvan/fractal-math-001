// Loops over many independent pixels or samples, on a BS::thread_pool.
// The environment variable CPPCHECKS_THREADS sets the number of threads (default: all hardware threads).
#pragma once

#include <cstddef>
#include <functional>

namespace sd {

unsigned thread_count();
// body(i) for every i in [0, n). Indices are handed out in small blocks, because the cost of one index
// varies by orders of magnitude (a pixel that escapes at level 4 against one iterated to level 200).
void par_for(std::size_t n, const std::function<void(std::size_t)>& body);

}  // namespace sd
