cmake_minimum_required(VERSION 3.18.3)

project(openRCWA
  DESCRIPTION "A free and open source RCWA solver"
  LANGUAGES C CXX)

# cmake/Modules ディレクトリをモジュールの検索パスに追加
set(CMAKE_MODULE_PATH ${CMAKE_MODULE_PATH} "${CMAKE_SOURCE_DIR}/cmake/Modules/")

include(sploosh_utils)
# compile option
set(CMAKE_C_STANDARD 11)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# ── Windows (MSVC) 対応 ──────────────────────────────────────────────
# libm は存在しない (MATH_LIB を空にする)。ソースは UTF-8 (日本語コメント)。
# M_PI 等は _USE_MATH_DEFINES が必要。
if(MSVC)
    # /bigobj: Eigen のテンプレートを多用する翻訳単位 (rcwa/, tests/) は
    # obj のセクション数が既定上限を超えて C1128 で落ちることがある。
    # /utf-8 (と /bigobj) は C/C++ にだけ直接渡す。nvcc は cl.exe 用の / オプションを
    # 理解しないので、CUDA ソースには -Xcompiler で中継する (WITH_CUDA=ON のとき)。
    add_compile_options("$<$<COMPILE_LANGUAGE:C,CXX>:/utf-8>" "$<$<COMPILE_LANGUAGE:C,CXX>:/bigobj>")
    add_compile_options("$<$<COMPILE_LANGUAGE:CUDA>:-Xcompiler=/utf-8>")
    add_compile_definitions(_USE_MATH_DEFINES _CRT_SECURE_NO_WARNINGS NOMINMAX)
    set(MATH_LIB "")
else()
    set(MATH_LIB m)
endif()

find_package(Threads REQUIRED)
find_package(OpenMP REQUIRED)

# CUDA を使用するかどうかを設定するオプションを追加
option(WITH_CUDA "Enable CUDA support" OFF)
if(WITH_CUDA)
    # CMAKE_CUDA_ARCHITECTURES を利用者が -D で与えたか (または環境変数 CUDAARCHS) を
    # 初回 configure で記憶する。enable_language(CUDA) の後は CMake 自身が既定値を
    # キャッシュに書くため、後からでは利用者指定と区別できない。
    if(NOT DEFINED OFD_CUDA_ARCH_USER_SPECIFIED)
        if(DEFINED CMAKE_CUDA_ARCHITECTURES OR DEFINED ENV{CUDAARCHS})
            set(OFD_CUDA_ARCH_USER_SPECIFIED ON CACHE INTERNAL "CMAKE_CUDA_ARCHITECTURES was given by the user")
        else()
            set(OFD_CUDA_ARCH_USER_SPECIFIED OFF CACHE INTERNAL "CMAKE_CUDA_ARCHITECTURES was given by the user")
        endif()
    endif()
    enable_language(CUDA)
    #set(CMAKE_CUDA_HOST_COMPILER /usr/bin/g++)
    message(STATUS ${CMAKE_CUDA_COMPILER})
    message(STATUS ${CMAKE_CUDA_HOST_COMPILER})
    # CUDAToolkit を探す
    find_package(CUDAToolkit REQUIRED)
    # 既定の GPU アーキテクチャ。-DCMAKE_CUDA_ARCHITECTURES=86 のように与えれば
    # そちらが優先される (例: RTX 30xx = 86, RTX 40xx = 89)。
    # CUDA 13 は sm_60 / sm_70 (Pascal / Volta) のサポートを打ち切ったため、
    # 従来の既定 60 のままだと nvcc 13 で "Unsupported gpu architecture" になる。
    # nvcc のメジャー版で既定を切り替える (13 以降は 75 = Turing 以降)。
    if(NOT OFD_CUDA_ARCH_USER_SPECIFIED)
        if(CMAKE_CUDA_COMPILER_VERSION VERSION_GREATER_EQUAL 13.0)
            set(CMAKE_CUDA_ARCHITECTURES 75)
        else()
            set(CMAKE_CUDA_ARCHITECTURES 60)
        endif()
    endif()
    message(STATUS "CUDA architectures: ${CMAKE_CUDA_ARCHITECTURES} (nvcc ${CMAKE_CUDA_COMPILER_VERSION})")

    # MAGMA (差分法 GPU ソルバの固有値計算で使用)
    find_path(MAGMA_INCLUDE_DIR magma_v2.h
        PATHS /usr/local/include /usr/include)
    find_library(MAGMA_LIBRARY NAMES magma
        PATHS /usr/local/lib /usr/lib /usr/lib/x86_64-linux-gnu)
    if(MAGMA_INCLUDE_DIR AND MAGMA_LIBRARY)
        message(STATUS "MAGMA が見つかりました: ${MAGMA_LIBRARY}")
        set(MAGMA_LIBRARIES ${MAGMA_LIBRARY} OpenMP::OpenMP_CXX)
    else()
        message(WARNING "MAGMA が見つかりません。GPU の差分法ソルバはビルドされません。")
        set(MAGMA_INCLUDE_DIR "")
        set(MAGMA_LIBRARIES "")
    endif()
endif()

# MPI を使用するかどうかを設定するオプションを追加
option(WITH_MPI "Enable MPI support" OFF)
# _MPI は MPI 版のターゲット (orcwa_mpi / orcwa_cuda_mpi) にだけ付ける。
# 全体に付けると、同じビルドで並べて作る直列の orcwa まで _MPI 付きで
# コンパイルされ、sol/ に #ifdef _MPI を足した途端に MPI 構成の orcwa だけが
# 壊れる (MPI_Init を呼ばずに MPI 関数を呼ぶ)。
if(WITH_MPI)
    find_package(MPI REQUIRED C)
endif()

# MKL はオプション扱い: 見つかれば LAPACKE 経由の固有値ソルバを使用し、
# 見つからなければ Eigen::ComplexEigenSolver にフォールバックする
find_package(MKL)
if(MKL_FOUND)
    message(STATUS "MKL libraries: ${MKL_LIBRARIES}")
    message(STATUS "MKL include directory: ${MKL_INCLUDE_DIR}")
    message(STATUS "MKL OpenMP type: ${MKL_OPENMP_TYPE}")
    message(STATUS "MKL OpenMP library: ${MKL_OPENMP_LIBRARY}")
    add_definitions(-DEIGEN_WITH_MKL_ALL -DUSE_MKL)
else()
    message(STATUS "MKL が見つかりません。Eigen の固有値ソルバを使用します。")
    # gdstk/utils.cpp が LAPACK (dgesv_) を直接呼ぶため、システム LAPACK で代替する。
    # Windows には標準 LAPACK が無いため必須にしない (orcwa 本体は Eigen ソルバで
    # 動作し、gdstk を使うのはテストバイナリのみ → WITH_RCWA=OFF で回避)
    if(WIN32)
        find_package(LAPACK)
    else()
        find_package(LAPACK REQUIRED)
    endif()
    set(MKL_LIBRARIES ${LAPACK_LIBRARIES})
    set(MKL_INCLUDE_DIR "")

    # LAPACKE (zgeev/cgeev) があれば、RCWA の固有値計算で
    # Eigen::ComplexEigenSolver より高速な LAPACKE 経由のソルバを使用する
    # LAPACKE の提供元は 2 通りあり、ヘッダとライブラリを必ず同じ提供元から
    # 取る (混在するとヘッダの宣言とリンク先の実体がずれる)。
    #   1. 独立した liblapacke (Linux の liblapacke-dev, Homebrew の lapack)
    #   2. openblas (vcpkg/Windows)。lapacke.h を include/openblas/ に置き、
    #      LAPACKE のシンボルは openblas ライブラリ自体が持つ
    # 呼び出し側が -DLAPACKE_INCLUDE_DIR / -DLAPACKE_LIBRARY を明示している
    # 場合 (macOS CI) は find_* がキャッシュ値をそのまま使うので影響しない。
    find_path(LAPACKE_INCLUDE_DIR lapacke.h)
    find_library(LAPACKE_LIBRARY NAMES lapacke)
    if(NOT (LAPACKE_INCLUDE_DIR AND LAPACKE_LIBRARY))
        unset(LAPACKE_INCLUDE_DIR CACHE)
        unset(LAPACKE_LIBRARY CACHE)
        find_path(LAPACKE_INCLUDE_DIR lapacke.h PATH_SUFFIXES openblas)
        find_library(LAPACKE_LIBRARY NAMES openblas)
    endif()
    if(LAPACKE_INCLUDE_DIR AND LAPACKE_LIBRARY)
        message(STATUS "LAPACKE が見つかりました: ${LAPACKE_LIBRARY}")
        add_definitions(-DUSE_LAPACKE)
        list(APPEND MKL_LIBRARIES ${LAPACKE_LIBRARY})
        set(MKL_INCLUDE_DIR ${LAPACKE_INCLUDE_DIR})
        # 静的な LAPACKE (vcpkg の lapack-reference 等) は lapack / blas 本体を
        # 内包しないため、見つかれば後ろに続けてリンクする (リンク順が重要)。
        # 共有ライブラリの環境 (Linux の liblapacke.so 等) では依存が埋まって
        # いるので、見つからなくても問題ない。
        find_library(LAPACK_CORE_LIBRARY NAMES lapack)
        find_library(BLAS_CORE_LIBRARY NAMES blas openblas cblas)
        if(LAPACK_CORE_LIBRARY)
            list(APPEND MKL_LIBRARIES ${LAPACK_CORE_LIBRARY})
        endif()
        if(BLAS_CORE_LIBRARY)
            list(APPEND MKL_LIBRARIES ${BLAS_CORE_LIBRARY})
        endif()
    else()
        message(STATUS "LAPACKE が見つかりません。Eigen の固有値ソルバを使用します。")
    endif()
endif()

find_package(Eigen3 CONFIG REQUIRED)  # バージョン指定なし: Homebrew の Eigen 5.x も受理する
# Eigen 5.x の config は旧来の EIGEN3_INCLUDE_DIRS 変数を提供しないため、
# include_directories() ベースの箇所 (tests/ 等) 向けにターゲットから補完する
if(NOT EIGEN3_INCLUDE_DIRS)
    get_target_property(EIGEN3_INCLUDE_DIRS Eigen3::Eigen INTERFACE_INCLUDE_DIRECTORIES)
endif()
if (EIGEN3_FOUND)
   message(STATUS "Found Eigen version ${EIGEN3_VERSION_STRING}: ${EIGEN3_INCLUDE_DIRS}")
endif ()

find_package(TBB)
if (TBB_FOUND)
    message(STATUS "Found Intel TBB version ${TBB_VERSION}: ${TBB_INCLUDE_DIRS} ${TBB_LIBRARIES}")
else()
    message(STATUS "TBB が見つかりません。TBB なしでビルドします。")
    set(TBB_LIBRARIES "")
    set(TBB_INCLUDE_DIRS "")
endif ()

include_directories(
    ${MKL_INCLUDE_DIR}
    ${EIGEN3_INCLUDE_DIRS}
    ${TBB_INCLUDE_DIRS}
)
if (WITH_CUDA)
    include_directories(${CUDAToolkit_INCLUDE_DIRS})
endif()

#対応 geometry数
#add_compile_definitions(_ID64)
add_compile_definitions(_ID32)
#add_compile_definitions(_ID16)

#output folder
set(CMAKE_BINARY_DIR ${CMAKE_SOURCE_DIR}/bin)
set(EXECUTABLE_OUTPUT_PATH ${CMAKE_BINARY_DIR})

if(WITH_MPI)
    file(GLOB MPI_SOURCES "mpi/*.c")
endif()
# 直列ソルバ (orcwa) のソース。orcwa は CUDA / MPI の有無によらず常にビルド
# するので、ここも常に定義する。
file(GLOB SOURCES "sol/*.c")
# setupNear.c は旧バージョン由来で未使用 (orcwa.h にない Fnorm を参照する)
list(REMOVE_ITEM SOURCES "${CMAKE_SOURCE_DIR}/sol/setupNear.c")

# HDF5パッケージの検索
find_package(HDF5 REQUIRED COMPONENTS C)
if (HDF5_FOUND)
    message(STATUS "HDF5 が見つかりました。HDF5 サポートを有効にします。")
    if (HDF5_IS_PARALLEL)
      # 並列 HDF5 の hdf5.h は mpi.h を取り込む (H5public.h)。ところが
      # FindHDF5 の HDF5::HDF5 は MPI のインクルードパスもライブラリも運ばない
      # ので、HDF5 を使うターゲットは "mpi.h: No such file or directory" で
      # コンパイルに失敗する。実際 WITH_MPI=ON で全ターゲットをビルドすると
      # orcwa_post が必ず落ちていた (CI は orcwa_mpi しかビルドしないので
      # 気づかれなかった)。HDF5::HDF5 に MPI を足して、HDF5 を使う全ターゲット
      # (直列の orcwa / orcwa_post を含む) に効かせる。
      # 直列プログラムは MPI_Init を呼ばないので直列のまま動く
      # (並列 HDF5 は H5P_DEFAULT で開けば直列にも使える)。
      if (NOT TARGET MPI::MPI_C)
        find_package(MPI QUIET COMPONENTS C)
      endif()
      if (TARGET MPI::MPI_C)
        target_link_libraries(HDF5::HDF5 INTERFACE MPI::MPI_C)
        message(STATUS "HDF5 は並列版: HDF5 を使うターゲットに MPI (ヘッダ/ライブラリ) を付けます")
      else()
        message(FATAL_ERROR
          "見つかった HDF5 は並列版 (mpi.h が要る) ですが MPI が見つかりません。\n"
          "  直列 HDF5 を使う: sudo apt-get install libhdf5-dev (HDF5_PREFER_PARALLEL を外す)\n"
          "  または MPI を入れる: sudo apt-get install libopenmpi-dev")
      endif()
    else()
      message(STATUS "HDF5 is not built with parallel support.")
      # mpi/solve.c と cuda_mpi/solve.cu は H5Pset_fapl_mpio /
      # H5Pset_dxpl_mpio を直接呼ぶため、直列 HDF5 ではリンクできない。
      # 従来はここで警告すら出さずに続行し、リンク段階で原因の分からない
      # undefined reference になっていたので、configure 時点で止める。
      if (WITH_MPI)
        message(FATAL_ERROR
          "WITH_MPI=ON には並列 HDF5 が必要ですが、見つかった HDF5 は直列版です。\n"
          "  Ubuntu: sudo apt-get install libhdf5-openmpi-dev\n"
          "  その後 -DHDF5_PREFER_PARALLEL=ON を付けて configure し直してください。\n"
          "  (直列 HDF5 のままだと H5Pset_fapl_mpio 等が undefined reference になります)")
      endif()
    endif()
endif()

# ============================================================
# RCWA ソルバ (rcwa/ core/ gdstk/ gpu/)
# OpenFDTD 由来の FDTD ソルバとは独立にビルドする
# ============================================================
option(WITH_RCWA "Build RCWA solver driver (orcwa_rcwa) and RCWA unit tests" ON)

# 旧世代テスト (test_gds_cpu / test_cpu / test_metasurface_cpu / test_cpu_diff) は
# gdstk/ と core/ に依存する。gdstk/utils.cpp は LAPACK の dgesv_ を直接呼ぶため
# 標準 LAPACK の無い Windows ではリンクできない。RCWA 本体 (rcwa/*.cpp) と
# test_rcwa_input はこれらに依存しないので、別オプションで切り離す。
if(MSVC)
    option(WITH_RCWA_LEGACY_TESTS "Build gdstk/core based legacy RCWA tests" OFF)
else()
    option(WITH_RCWA_LEGACY_TESTS "Build gdstk/core based legacy RCWA tests" ON)
endif()

set(ROOT_SRC_DIR ${CMAKE_SOURCE_DIR})
set(ROOT_TESTS_DIR ${CMAKE_SOURCE_DIR}/bin/tests)

file(GLOB RCWA_SRC_FILES "${CMAKE_SOURCE_DIR}/rcwa/*.cpp")
file(GLOB GDSTK_SRC_FILES
    "${CMAKE_SOURCE_DIR}/gdstk/*.cpp"
    "${CMAKE_SOURCE_DIR}/gdstk/clipperlib/*.cpp")
file(GLOB CORE_SRC_FILES "${CMAKE_SOURCE_DIR}/core/*.cpp")
if(WITH_CUDA)
    file(GLOB GPU_SRC_FILES
        "${CMAKE_SOURCE_DIR}/gpu/*.cu"
        "${CMAKE_SOURCE_DIR}/gpu/*.cpp")
endif()

# rcwa/, core/, gdstk/, utils/ を "rcwa/xxx.h" 形式で include できるようにする
include_directories(${CMAKE_SOURCE_DIR})

if(WITH_RCWA)
    # tests/CMakeLists.txt は BUILD_GPU を参照する
    set(BUILD_GPU ${WITH_CUDA})
    add_subdirectory(tests)

    # .orcwa 入力ファイルを RCWA ソルバで解く実行ファイル
    # (FDTD ソルバと同じ入力形式を共有し、層状周期構造として解釈する)
    add_executable(orcwa_rcwa
        ${CMAKE_SOURCE_DIR}/src/rcwa_Main.cpp
        ${CMAKE_SOURCE_DIR}/sol/rcwa_hdf5.c
        ${RCWA_SRC_FILES})
    target_include_directories(orcwa_rcwa PUBLIC
        ${CMAKE_SOURCE_DIR}
        ${CMAKE_SOURCE_DIR}/include   # rcwa_hdf5.h
        ${MKL_INCLUDE_DIR}
        ${EIGEN3_INCLUDE_DIRS})
    # libm は MATH_LIB 経由 (MSVC では空)。C++ ランタイムは CXX ターゲットに
    # CMake が自動でリンクするため stdc++ の明示は不要。
    target_link_libraries(orcwa_rcwa PRIVATE
        ${MKL_LIBRARIES}
        ${TBB_LIBRARIES}
        ${MATH_LIB} HDF5::HDF5)
    set_property(TARGET orcwa_rcwa PROPERTY CXX_STANDARD 17)
endif()

# ============================================================
# FDTD ソルバ (OpenFDTD 由来: sol/ mpi/ cuda/ cuda_mpi/)
# ============================================================
# CUDA が見つかった場合のみターゲットをビルド
if (WITH_CUDA)
    if (CUDAToolkit_FOUND)
        #CC : nvcc
        message(STATUS "CUDA が見つかりました。CUDA サポートを有効にします。")

        set(SOURCES2
            ${CMAKE_SOURCE_DIR}/sol/input_data.c
            ${CMAKE_SOURCE_DIR}/sol/input2.c
            ${CMAKE_SOURCE_DIR}/sol/monitor.c
            ${CMAKE_SOURCE_DIR}/sol/memallocfree1.c
            ${CMAKE_SOURCE_DIR}/sol/memallocfree3.c
            ${CMAKE_SOURCE_DIR}/sol/setup.c
            ${CMAKE_SOURCE_DIR}/sol/setupSize.c
            ${CMAKE_SOURCE_DIR}/sol/setupDispersion.c
            ${CMAKE_SOURCE_DIR}/sol/setupDft.c
            ${CMAKE_SOURCE_DIR}/sol/setupMurHx.c
            ${CMAKE_SOURCE_DIR}/sol/setupMurHy.c
            ${CMAKE_SOURCE_DIR}/sol/setupMurHz.c
            ${CMAKE_SOURCE_DIR}/sol/setupPmlEx.c
            ${CMAKE_SOURCE_DIR}/sol/setupPmlEy.c
            ${CMAKE_SOURCE_DIR}/sol/setupPmlEz.c
            ${CMAKE_SOURCE_DIR}/sol/setupPmlHx.c
            ${CMAKE_SOURCE_DIR}/sol/setupPmlHy.c
            ${CMAKE_SOURCE_DIR}/sol/setupPmlHz.c
            ${CMAKE_SOURCE_DIR}/sol/setupPml.c
            ${CMAKE_SOURCE_DIR}/sol/vfeed.c
            ${CMAKE_SOURCE_DIR}/sol/nearfield_c.c
            ${CMAKE_SOURCE_DIR}/sol/outputChars.c
            ${CMAKE_SOURCE_DIR}/sol/outputZin.c
            ${CMAKE_SOURCE_DIR}/sol/outputSpara.c
            ${CMAKE_SOURCE_DIR}/sol/outputCoupling.c
            ${CMAKE_SOURCE_DIR}/sol/outputCross.c
            ${CMAKE_SOURCE_DIR}/sol/setup_vector.c
            ${CMAKE_SOURCE_DIR}/sol/setupId.c
            ${CMAKE_SOURCE_DIR}/sol/ingeometry.c
            ${CMAKE_SOURCE_DIR}/sol/geomlines.c
            ${CMAKE_SOURCE_DIR}/sol/farfield.c
            ${CMAKE_SOURCE_DIR}/sol/writeout.c
            ${CMAKE_SOURCE_DIR}/sol/powerloss.c
            ${CMAKE_SOURCE_DIR}/sol/h5cells.c
            ${CMAKE_SOURCE_DIR}/sol/utils.c
            ${CMAKE_SOURCE_DIR}/sol/cputime.c
            ${CMAKE_SOURCE_DIR}/sol/plot3dGeom.c
            ${CMAKE_SOURCE_DIR}/sol/ev3d.c
        )

        # CUDA の設定を指定
        set(CUDA_NVCC_FLAGS "${CUDA_NVCC_FLAGS} -gencode arch=compute_60,code=sm_60")

        # Add CUDA executable
        if (WITH_MPI)
            # Add CUDA source files(reject solve.cu)
            set(CUDA_SOURCES2
                ${CMAKE_SOURCE_DIR}/cuda/average.cu
                ${CMAKE_SOURCE_DIR}/cuda/check_gpu.cu
                ${CMAKE_SOURCE_DIR}/cuda/cuda_memory.cu
                ${CMAKE_SOURCE_DIR}/cuda/dftNear3d.cu
                ${CMAKE_SOURCE_DIR}/cuda/dispersionEx.cu
                ${CMAKE_SOURCE_DIR}/cuda/dispersionEy.cu
                ${CMAKE_SOURCE_DIR}/cuda/dispersionEz.cu
                ${CMAKE_SOURCE_DIR}/cuda/efeed.cu
                ${CMAKE_SOURCE_DIR}/cuda/eload.cu
                ${CMAKE_SOURCE_DIR}/cuda/info_gpu.cu
                ${CMAKE_SOURCE_DIR}/cuda/initfield.cu
                ${CMAKE_SOURCE_DIR}/cuda/memallocfree2_gpu.cu
                ${CMAKE_SOURCE_DIR}/cuda/memallocfree3_gpu.cu
                ${CMAKE_SOURCE_DIR}/cuda/murH.cu
                ${CMAKE_SOURCE_DIR}/cuda/pbcx.cu
                ${CMAKE_SOURCE_DIR}/cuda/pbcy.cu
                ${CMAKE_SOURCE_DIR}/cuda/pbcz.cu
                ${CMAKE_SOURCE_DIR}/cuda/pmlEx.cu
                ${CMAKE_SOURCE_DIR}/cuda/pmlEy.cu
                ${CMAKE_SOURCE_DIR}/cuda/pmlEz.cu
                ${CMAKE_SOURCE_DIR}/cuda/pmlHx.cu
                ${CMAKE_SOURCE_DIR}/cuda/pmlHy.cu
                ${CMAKE_SOURCE_DIR}/cuda/pmlHz.cu
                ${CMAKE_SOURCE_DIR}/cuda/setup_gpu.cu
                ${CMAKE_SOURCE_DIR}/cuda/updateEx.cu
                ${CMAKE_SOURCE_DIR}/cuda/updateEy.cu
                ${CMAKE_SOURCE_DIR}/cuda/updateEz.cu
                ${CMAKE_SOURCE_DIR}/cuda/updateHx.cu
                ${CMAKE_SOURCE_DIR}/cuda/updateHy.cu
                ${CMAKE_SOURCE_DIR}/cuda/updateHz.cu
                ${CMAKE_SOURCE_DIR}/cuda/vpoint.cu
            )

            set(MPI_SOURCES2
                ${CMAKE_SOURCE_DIR}/mpi/comm.c
                ${CMAKE_SOURCE_DIR}/mpi/setup_mpi.c
            )

            file(GLOB CUDA_MPI_SOURCES "cuda_mpi/*.cu")
            add_library(orcwa_cuda_libmpi ${SOURCES2} ${MPI_SOURCES2} ${CUDA_MPI_SOURCES} ${CUDA_SOURCES2})
            target_include_directories(orcwa_cuda_libmpi PUBLIC "${PROJECT_SOURCE_DIR}/include")
            target_link_libraries(orcwa_cuda_libmpi PRIVATE ${CUDA_LIBRARIES})
            target_link_libraries(orcwa_cuda_libmpi PRIVATE OpenMP::OpenMP_C Threads::Threads ${MATH_LIB})
            target_link_libraries(orcwa_cuda_libmpi PRIVATE MPI::MPI_C HDF5::HDF5)
            target_compile_definitions(orcwa_cuda_libmpi PRIVATE _MPI)

            add_executable(orcwa_cuda_mpi src/cuda_mpi_Main.cu)
            if(MSVC)
                # MSVC の既定スタック 1MB では FDTD ループが不足する (CPU 版と同じ 16MB)
                target_link_options(orcwa_cuda_mpi PRIVATE /STACK:16777216)
            endif()
            target_include_directories(orcwa_cuda_mpi PUBLIC "${PROJECT_SOURCE_DIR}/include")
            target_link_libraries(orcwa_cuda_mpi PRIVATE orcwa_cuda_libmpi)
            target_link_libraries(orcwa_cuda_mpi PRIVATE ${CUDA_LIBRARIES})
            target_link_libraries(orcwa_cuda_mpi PRIVATE OpenMP::OpenMP_C Threads::Threads ${MATH_LIB})
            target_link_libraries(orcwa_cuda_mpi PRIVATE MPI::MPI_C HDF5::HDF5)
            target_compile_definitions(orcwa_cuda_mpi PRIVATE _MPI)
        else ()
            # Add CUDA source files
            set(CUDA_SOURCES
                ${CMAKE_SOURCE_DIR}/cuda/average.cu
                ${CMAKE_SOURCE_DIR}/cuda/check_gpu.cu
                ${CMAKE_SOURCE_DIR}/cuda/cuda_memory.cu
                ${CMAKE_SOURCE_DIR}/cuda/dftNear3d.cu
                ${CMAKE_SOURCE_DIR}/cuda/dispersionEx.cu
                ${CMAKE_SOURCE_DIR}/cuda/dispersionEy.cu
                ${CMAKE_SOURCE_DIR}/cuda/dispersionEz.cu
                ${CMAKE_SOURCE_DIR}/cuda/efeed.cu
                ${CMAKE_SOURCE_DIR}/cuda/eload.cu
                ${CMAKE_SOURCE_DIR}/cuda/info_gpu.cu
                ${CMAKE_SOURCE_DIR}/cuda/initfield.cu
                ${CMAKE_SOURCE_DIR}/cuda/memallocfree2_gpu.cu
                ${CMAKE_SOURCE_DIR}/cuda/memallocfree3_gpu.cu
                ${CMAKE_SOURCE_DIR}/cuda/murH.cu
                ${CMAKE_SOURCE_DIR}/cuda/pbcx.cu
                ${CMAKE_SOURCE_DIR}/cuda/pbcy.cu
                ${CMAKE_SOURCE_DIR}/cuda/pbcz.cu
                ${CMAKE_SOURCE_DIR}/cuda/pmlEx.cu
                ${CMAKE_SOURCE_DIR}/cuda/pmlEy.cu
                ${CMAKE_SOURCE_DIR}/cuda/pmlEz.cu
                ${CMAKE_SOURCE_DIR}/cuda/pmlHx.cu
                ${CMAKE_SOURCE_DIR}/cuda/pmlHy.cu
                ${CMAKE_SOURCE_DIR}/cuda/pmlHz.cu
                ${CMAKE_SOURCE_DIR}/cuda/setup_gpu.cu
                ${CMAKE_SOURCE_DIR}/cuda/solve.cu
                ${CMAKE_SOURCE_DIR}/cuda/updateEx.cu
                ${CMAKE_SOURCE_DIR}/cuda/updateEy.cu
                ${CMAKE_SOURCE_DIR}/cuda/updateEz.cu
                ${CMAKE_SOURCE_DIR}/cuda/updateHx.cu
                ${CMAKE_SOURCE_DIR}/cuda/updateHy.cu
                ${CMAKE_SOURCE_DIR}/cuda/updateHz.cu
                ${CMAKE_SOURCE_DIR}/cuda/vpoint.cu
            )

            add_executable(orcwa_cuda ${SOURCES2} ${CUDA_SOURCES} src/cuda_Main.cu)
            if(MSVC)
                # MSVC の既定スタック 1MB では FDTD ループが不足する (CPU 版と同じ 16MB)
                target_link_options(orcwa_cuda PRIVATE /STACK:16777216)
            endif()
            target_include_directories(orcwa_cuda PUBLIC "${PROJECT_SOURCE_DIR}/include")

            # Link CUDA libraries
            target_link_libraries(orcwa_cuda PRIVATE ${CUDA_LIBRARIES})

            # Link OpenMP libraries to the target
            if(OpenMP_C_FOUND)
                message(STATUS "OpenMP FOUND.")
                target_link_libraries(orcwa_cuda PRIVATE OpenMP::OpenMP_C Threads::Threads)
                target_link_libraries(orcwa_cuda PRIVATE ${MATH_LIB} HDF5::HDF5)
            else()
                message(STATUS "OpenMP not FOUND.")
                target_link_libraries(orcwa_cuda PRIVATE Threads::Threads)
                target_link_libraries(orcwa_cuda PRIVATE ${MATH_LIB} HDF5::HDF5)
            endif()
        endif()
    else()
        message(WARNING "CUDA が見つかりませんでした。CUDA サポートは無効です。")
    endif()
else()
    if(WITH_MPI)
        #solve.c reject
        set(SOURCES3
            ${CMAKE_SOURCE_DIR}/sol/average.c
            ${CMAKE_SOURCE_DIR}/sol/cputime.c
            ${CMAKE_SOURCE_DIR}/sol/dftNear3d.c
            ${CMAKE_SOURCE_DIR}/sol/dispersionEx.c
            ${CMAKE_SOURCE_DIR}/sol/dispersionEy.c
            ${CMAKE_SOURCE_DIR}/sol/dispersionEz.c
            ${CMAKE_SOURCE_DIR}/sol/efeed.c
            ${CMAKE_SOURCE_DIR}/sol/eload.c
            ${CMAKE_SOURCE_DIR}/sol/ev3d.c
            ${CMAKE_SOURCE_DIR}/sol/farfield.c
            ${CMAKE_SOURCE_DIR}/sol/geomlines.c
            ${CMAKE_SOURCE_DIR}/sol/ingeometry.c
            ${CMAKE_SOURCE_DIR}/sol/initfield.c
            ${CMAKE_SOURCE_DIR}/sol/input_data.c
            ${CMAKE_SOURCE_DIR}/sol/input2.c
            ${CMAKE_SOURCE_DIR}/sol/memallocfree1.c
            ${CMAKE_SOURCE_DIR}/sol/memallocfree2.c
            ${CMAKE_SOURCE_DIR}/sol/memallocfree3.c
            ${CMAKE_SOURCE_DIR}/sol/monitor.c
            ${CMAKE_SOURCE_DIR}/sol/murH.c
            ${CMAKE_SOURCE_DIR}/sol/nearfield_c.c
            ${CMAKE_SOURCE_DIR}/sol/outputChars.c
            ${CMAKE_SOURCE_DIR}/sol/outputCoupling.c
            ${CMAKE_SOURCE_DIR}/sol/outputCross.c
            ${CMAKE_SOURCE_DIR}/sol/outputSpara.c
            ${CMAKE_SOURCE_DIR}/sol/outputZin.c
            ${CMAKE_SOURCE_DIR}/sol/pbcx.c
            ${CMAKE_SOURCE_DIR}/sol/pbcy.c
            ${CMAKE_SOURCE_DIR}/sol/pbcz.c
            ${CMAKE_SOURCE_DIR}/sol/plot3dGeom.c
            ${CMAKE_SOURCE_DIR}/sol/pmlEx.c
            ${CMAKE_SOURCE_DIR}/sol/pmlEy.c
            ${CMAKE_SOURCE_DIR}/sol/pmlEz.c
            ${CMAKE_SOURCE_DIR}/sol/pmlHx.c
            ${CMAKE_SOURCE_DIR}/sol/pmlHy.c
            ${CMAKE_SOURCE_DIR}/sol/pmlHz.c
            ${CMAKE_SOURCE_DIR}/sol/setup.c
            ${CMAKE_SOURCE_DIR}/sol/setup_vector.c
            ${CMAKE_SOURCE_DIR}/sol/setupDft.c
            ${CMAKE_SOURCE_DIR}/sol/setupDispersion.c
            ${CMAKE_SOURCE_DIR}/sol/setupId.c
            ${CMAKE_SOURCE_DIR}/sol/setupMurHx.c
            ${CMAKE_SOURCE_DIR}/sol/setupMurHy.c
            ${CMAKE_SOURCE_DIR}/sol/setupMurHz.c
            ${CMAKE_SOURCE_DIR}/sol/setupPml.c
            ${CMAKE_SOURCE_DIR}/sol/setupPmlEx.c
            ${CMAKE_SOURCE_DIR}/sol/setupPmlEy.c
            ${CMAKE_SOURCE_DIR}/sol/setupPmlEz.c
            ${CMAKE_SOURCE_DIR}/sol/setupPmlHx.c
            ${CMAKE_SOURCE_DIR}/sol/setupPmlHy.c
            ${CMAKE_SOURCE_DIR}/sol/setupPmlHz.c
            ${CMAKE_SOURCE_DIR}/sol/setupSize.c
            ${CMAKE_SOURCE_DIR}/sol/updateEx.c
            ${CMAKE_SOURCE_DIR}/sol/updateEy.c
            ${CMAKE_SOURCE_DIR}/sol/updateEz.c
            ${CMAKE_SOURCE_DIR}/sol/updateHx.c
            ${CMAKE_SOURCE_DIR}/sol/updateHy.c
            ${CMAKE_SOURCE_DIR}/sol/updateHz.c
            ${CMAKE_SOURCE_DIR}/sol/powerloss.c
            ${CMAKE_SOURCE_DIR}/sol/utils.c
            ${CMAKE_SOURCE_DIR}/sol/vfeed.c
            ${CMAKE_SOURCE_DIR}/sol/vpoint.c
            ${CMAKE_SOURCE_DIR}/sol/writeout.c
        )

        add_executable(orcwa_mpi ${SOURCES3} ${MPI_SOURCES} src/mpi_Main.c)
        if(MSVC)
            # MSVC の既定スタック 1MB では FDTD ループが不足する (CPU 版と同じ 16MB)
            target_link_options(orcwa_mpi PRIVATE /STACK:16777216)
        endif()

        # Include directories for header files
        target_include_directories(orcwa_mpi PUBLIC "${PROJECT_SOURCE_DIR}/include")

        target_link_libraries(orcwa_mpi PRIVATE OpenMP::OpenMP_C Threads::Threads ${MATH_LIB})
        target_link_libraries(orcwa_mpi PRIVATE MPI::MPI_C HDF5::HDF5)
        target_compile_definitions(orcwa_mpi PRIVATE _MPI)
    endif()
endif()

# ── orcwa (CPU + RCWA コア) は構成によらず常にビルドする ──────────────────
# RCWA 入力 (rcwalayer) を解けるのは RCWA コアに結線された orcwa だけで、
# orcwa_mpi / orcwa_cuda / orcwa_cuda_mpi は "orcwa を使え" と案内して止まる。
# 以前は orcwa を CUDA でも MPI でもない構成でしか作らなかったため、
# WITH_MPI / WITH_CUDA を有効にしたビルドには案内先の orcwa 自体が無かった。
# RCWA コア (rcwa/*.cpp) を sol/rcwa_bridge.cpp 経由で orcwa に結線する
add_executable(orcwa ${SOURCES} src/sol_Main.c
    sol/rcwa_bridge.cpp sol/rcwa_hdf5.c ${RCWA_SRC_FILES})
if(MSVC)
    # MSVC の既定スタック 1MB では FDTD ループが不足する
    target_link_options(orcwa PRIVATE /STACK:16777216)
endif()

# Eigen 内部の OpenMP 並列 GEMM を無効化する。
# macOS (AppleClang + -Xclang -fopenmp + libomp) では並列 GEMM が
# 計算結果を壊し、RCWA の回折効率が非決定的に破綻する。
# RCWA の行列サイズでは並列化の利得も無い。
target_compile_definitions(orcwa PRIVATE EIGEN_DONT_PARALLELIZE)

# Include directories for header files
target_include_directories(orcwa PUBLIC "${PROJECT_SOURCE_DIR}/include")

# Link OpenMP libraries to the target
# (C++ ソースを含むためリンカは CXX、MKL_LIBRARIES は
#  MKL 未検出時 LAPACK/LAPACKE を指す)
if(OpenMP_C_FOUND)
    target_link_libraries(orcwa PRIVATE OpenMP::OpenMP_C OpenMP::OpenMP_CXX
        ${MATH_LIB} HDF5::HDF5 ${MKL_LIBRARIES} ${TBB_LIBRARIES})
else()
    target_link_libraries(orcwa PRIVATE ${MATH_LIB} HDF5::HDF5
        ${MKL_LIBRARIES} ${TBB_LIBRARIES})
endif()

option(WITH_POST "Enable Prepost Tool" ON)
if (WITH_POST)
    file(GLOB POST_SOURCES "post/*.c")
    set(POST_SOL_SOURCES
        ${CMAKE_SOURCE_DIR}/sol/nearfield_c.c
        ${CMAKE_SOURCE_DIR}/sol/farfield.c
        ${CMAKE_SOURCE_DIR}/sol/outputCoupling.c
        ${CMAKE_SOURCE_DIR}/sol/utils.c
        ${CMAKE_SOURCE_DIR}/sol/ev3d.c
    )

    add_executable(orcwa_post ${POST_SOURCES} ${POST_SOL_SOURCES} src/post_Main.c)
    if(MSVC)
        target_link_options(orcwa_post PRIVATE /STACK:16777216)
    endif()

    # Include directories for header files
    target_include_directories(orcwa_post PUBLIC "${PROJECT_SOURCE_DIR}/include")

    target_link_libraries(orcwa_post PRIVATE OpenMP::OpenMP_C ${MATH_LIB} HDF5::HDF5)
endif()

option(WITH_DATALIB "Build C data-creation library and samples" ON)
if(WITH_DATALIB)
    add_library(orcwa_datalib STATIC datalib/orcwa_datalib.c)
    target_include_directories(orcwa_datalib PUBLIC "${CMAKE_SOURCE_DIR}/datalib")

    add_executable(sample_rcwa_grating datalib/sample_rcwa_grating.c)
    target_link_libraries(sample_rcwa_grating PRIVATE orcwa_datalib)
endif()

# ============================================================
# CTest: RCWA の回帰テスト (ctest --test-dir build で実行)
#   rcwa_unit         : test_rcwa_input (.orcwa パーサ / ドライバ / 場出力)
#   rcwa_ofd_*        : .ofd 経路 (orcwa 内蔵ブリッジ) の 2D 格子・分散・次数別効率・
#                       入射角・円/楕円の層
#   rcwa_core_integrators : core/ の積分器 (解析解・収束・積分器どうしの一致)。
#                       WITH_RCWA_LEGACY_TESTS (MSVC では OFF) のときだけ
# .ofd 経路のテストは Python 3 のスクリプト (ci/check_rcwa_ofd_*.py) で、
# orcwa を実際に走らせて解析解・対称性・.orcwa 経路との一致を確かめる。
# CI も同じスクリプトを直接呼んでいる。
# ============================================================
if(WITH_RCWA)
    enable_testing()
    add_test(NAME rcwa_unit COMMAND test_rcwa_input)
    if(TARGET test_core_integrators)
        add_test(NAME rcwa_core_integrators COMMAND test_core_integrators)
    endif()
    find_package(Python3 COMPONENTS Interpreter QUIET)
    if(Python3_Interpreter_FOUND)
        add_test(NAME rcwa_ofd_2d
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/ci/check_rcwa_ofd2d.py
                    --orcwa $<TARGET_FILE:orcwa> --orcwa-rcwa $<TARGET_FILE:orcwa_rcwa>)
        add_test(NAME rcwa_ofd_dispersion
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/ci/check_rcwa_ofd_dispersion.py
                    --orcwa $<TARGET_FILE:orcwa> --orcwa-rcwa $<TARGET_FILE:orcwa_rcwa>
                    --sample ${CMAKE_SOURCE_DIR}/data/sample/rcwa_metal_drude.orcwa)
        add_test(NAME rcwa_ofd_orders
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/ci/check_rcwa_ofd_orders.py
                    --orcwa $<TARGET_FILE:orcwa>)
        add_test(NAME rcwa_ofd_amplitudes
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/ci/check_rcwa_ofd_amplitudes.py
                    --orcwa $<TARGET_FILE:orcwa>)
        add_test(NAME rcwa_ofd_incidence
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/ci/check_rcwa_ofd_incidence.py
                    --orcwa $<TARGET_FILE:orcwa>)
        add_test(NAME rcwa_ofd_shapes
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/ci/check_rcwa_ofd_shapes.py
                    --orcwa $<TARGET_FILE:orcwa>)
    else()
        message(STATUS "Python 3 が見つからないので .ofd 経路の RCWA テスト (ctest) は登録しません")
    endif()
endif()
