#include "parallel.hpp"

#include "BS_thread_pool.hpp"

#include <cstdlib>
#include <thread>

namespace sd {

namespace {
unsigned wanted_threads() {
  if (const char* s = std::getenv("CPPCHECKS_THREADS")) {
    const int n = std::atoi(s);
    if (n > 0) return static_cast<unsigned>(n);
  }
  const unsigned h = std::thread::hardware_concurrency();
  return h ? h : 1;
}
BS::thread_pool<>& pool() {
  static BS::thread_pool<> p(wanted_threads());
  return p;
}
}  // namespace

unsigned thread_count() { return static_cast<unsigned>(pool().get_thread_count()); }

void par_for(std::size_t n, const std::function<void(std::size_t)>& body) {
  if (n == 0) return;
  std::size_t blocks = static_cast<std::size_t>(thread_count()) * 64;
  if (blocks > n) blocks = n;
  pool().detach_blocks(
      std::size_t(0), n,
      [&body](std::size_t a, std::size_t b) {
        for (std::size_t i = a; i < b; ++i) body(i);
      },
      blocks);
  pool().wait();
}

}  // namespace sd
