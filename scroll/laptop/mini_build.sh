#!/usr/bin/env bash
# Builds only vc_gen_normalgrids and its unit tests from a villa checkout, without Qt,
# Ceres or the rest of VC3D. For sanitizers and for platforms where that is all we need.
#   ./mini_build.sh SOURCE BUILD [cmake arguments...]
set -euo pipefail
source="$(cd "$1" && pwd)"; mkdir -p "$2"; build="$(cd "$2" && pwd)"; shift 2
mkdir -p "$build/project"
cat > "$build/project/CMakeLists.txt" <<'X'
cmake_minimum_required(VERSION 3.25)
project(ng C CXX)
set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_SCAN_FOR_MODULES OFF)
set(CMAKE_POLICY_DEFAULT_CMP0077 NEW)
set(VC_READER_BUILD_PYTHON OFF)
set(VC_READER_ENABLE_CUDA OFF)
set(READER "${VILLA}/vc_reader" CACHE PATH "reader sources")
if(CMAKE_SYSTEM_PROCESSOR MATCHES "^(x86_64|AMD64)$")
    add_compile_options(-march=x86-64-v3)
elseif(NOT APPLE)
    add_compile_options(-march=armv8.2-a)
endif()
add_compile_options(${EXTRA})
add_link_options(${EXTRA})
find_package(OpenMP REQUIRED)
find_package(OpenCV QUIET COMPONENTS core imgproc)
if(NOT OpenCV_FOUND)
    find_library(OPENCV_CORE opencv_core REQUIRED)
    find_library(OPENCV_IMGPROC opencv_imgproc REQUIRED)
    set(OpenCV_LIBS ${OPENCV_CORE} ${OPENCV_IMGPROC})
endif()
find_library(BOOST_PO NAMES boost_program_options boost_program_options-mt REQUIRED)
find_path(BOOST_INC boost/program_options.hpp REQUIRED)
add_subdirectory(${READER} vc_reader)
set(VC ${VILLA}/volume-cartographer)
add_library(core STATIC ${VC}/core/src/GridStore.cpp ${VC}/core/src/normalgridtools.cpp ${VC}/core/src/RemoteGridFile.cpp
    ${VC}/core/src/ImageMat.cpp ${VC}/core/src/AnonymousPages.cpp ${VILLA}/vc_object_store/src/MemMap.cpp)
target_include_directories(core PUBLIC ${VC}/core/include ${VILLA}/vc_object_store/include ${OpenCV_INCLUDE_DIRS} ${BOOST_INC})
target_link_libraries(core PUBLIC vc_reader::reader vc_reader::thinning OpenMP::OpenMP_CXX ${OpenCV_LIBS})
add_executable(vc_gen_normalgrids ${VC}/apps/src/vc_gen_normalgrids.cpp)
target_link_libraries(vc_gen_normalgrids PRIVATE core ${BOOST_PO})
add_executable(test_normal_grid_generate ${VC}/core/test/test_normal_grid_generate.cpp)
target_include_directories(test_normal_grid_generate PRIVATE ${VC}/core/test/doctest_compat ${VC}/core/test)
target_link_libraries(test_normal_grid_generate PRIVATE core)
add_executable(test_native_thinning ${VILLA}/vc_reader/tests/cpp/test_native_thinning.cpp)
target_include_directories(test_native_thinning PRIVATE ${VILLA}/vc_reader/src/cpp)
target_link_libraries(test_native_thinning PRIVATE vc_reader::thinning)
X
cmake -S "$build/project" -B "$build" -G Ninja -DVILLA="$source" -DCMAKE_BUILD_TYPE=Release "$@"
cmake --build "$build" --parallel "${JOBS:-4}" --target vc_gen_normalgrids test_normal_grid_generate test_native_thinning
