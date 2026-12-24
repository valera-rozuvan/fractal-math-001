# Third-party code, all header-only, fetched at pinned tags.
#
#   Boost.Multiprecision  cpp_bin_float (the 256-bit numbers) and cpp_int (exact sheet indices)
#   Boost.Config          the one thing Boost.Multiprecision needs in standalone mode
#   BS::thread_pool       a C++17 thread pool on std::thread (macOS/clang, Windows/MSVC, Linux)
#
# Offline build: point FETCHCONTENT_SOURCE_DIR_BOOST_MULTIPRECISION, FETCHCONTENT_SOURCE_DIR_BOOST_CONFIG
# and FETCHCONTENT_SOURCE_DIR_BS_THREAD_POOL at local copies.
include(FetchContent)

set(CPPCHECKS_BOOST_TAG "boost-1.93.0" CACHE STRING "Tag of boostorg/multiprecision and boostorg/config")
set(CPPCHECKS_THREAD_POOL_TAG "v5.1.0" CACHE STRING "Tag of bshoshany/thread-pool")

# SOURCE_SUBDIR names a directory without a CMakeLists.txt, so that only the headers are fetched and the
# build scripts of the libraries themselves (which expect the rest of Boost) are not run.
FetchContent_Declare(boost_multiprecision
  GIT_REPOSITORY https://github.com/boostorg/multiprecision.git
  GIT_TAG ${CPPCHECKS_BOOST_TAG}
  GIT_SHALLOW TRUE
  SOURCE_SUBDIR cpp-checks-headers-only)
FetchContent_Declare(boost_config
  GIT_REPOSITORY https://github.com/boostorg/config.git
  GIT_TAG ${CPPCHECKS_BOOST_TAG}
  GIT_SHALLOW TRUE
  SOURCE_SUBDIR cpp-checks-headers-only)
FetchContent_Declare(bs_thread_pool
  GIT_REPOSITORY https://github.com/bshoshany/thread-pool.git
  GIT_TAG ${CPPCHECKS_THREAD_POOL_TAG}
  GIT_SHALLOW TRUE
  SOURCE_SUBDIR cpp-checks-headers-only)
FetchContent_MakeAvailable(boost_multiprecision boost_config bs_thread_pool)

add_library(cppchecks_deps INTERFACE)
target_include_directories(cppchecks_deps SYSTEM INTERFACE
  ${boost_multiprecision_SOURCE_DIR}/include
  ${boost_config_SOURCE_DIR}/include
  ${bs_thread_pool_SOURCE_DIR}/include)
target_compile_definitions(cppchecks_deps INTERFACE BOOST_MP_STANDALONE)
