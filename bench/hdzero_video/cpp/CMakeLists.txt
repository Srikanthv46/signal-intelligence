# HDZero live picture decoder (bench) in C++.
#   cmake -S bench/hdzero_video/cpp -B bench/hdzero_video/cpp/build -G Ninja -DCMAKE_BUILD_TYPE=Release
#   nice -n 19 ninja -C bench/hdzero_video/cpp/build -j2
cmake_minimum_required(VERSION 3.16)
project(hdz_live CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()
set(CMAKE_CXX_FLAGS_RELEASE "-O3")          # no -ffast-math: the numerics follow numpy bit for bit

if(NOT HDZ_POCKETFFT_DIR)                    # a vendored copy passes its own
  set(HDZ_POCKETFFT_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../../../c++/third_party/pocketfft)   # BSD-3
endif()
find_package(Threads REQUIRED)

# ---- front end: IQ -> 27 MSps -> equalised cells (front*.cpp) ----
add_library(hdz_front STATIC front.cpp front_resample.cpp)
target_include_directories(hdz_front PUBLIC ${CMAKE_CURRENT_SOURCE_DIR} PRIVATE ${HDZ_POCKETFFT_DIR})
# explicit std::fma where numpy fuses, plain multiply-add elsewhere: the compiler must not contract on its own
target_compile_options(hdz_front PRIVATE -ffp-contract=off)
target_link_libraries(hdz_front PUBLIC Threads::Threads)

add_executable(front_parity front_parity.cpp)
target_link_libraries(front_parity PRIVATE hdz_front)

# ---- live decoder: cells, repair, oracle link, C API (libhdz_live, loaded by live.py CppDecoder) ----
add_library(hdz_live SHARED cells.cpp render.cpp repair.cpp api.cpp)
target_link_libraries(hdz_live PRIVATE hdz_front)
set_target_properties(hdz_live PROPERTIES CXX_VISIBILITY_PRESET hidden VISIBILITY_INLINES_HIDDEN ON
                      POSITION_INDEPENDENT_CODE ON)
set_target_properties(hdz_front PROPERTIES POSITION_INDEPENDENT_CODE ON)
