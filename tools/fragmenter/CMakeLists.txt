cmake_minimum_required(VERSION 3.22)

# The fragmenter is its own project: it builds without metalquicha and is meant
# to be distributed apart from it. Its only dependency is pic.
project(
  mqc-fragmenter
  LANGUAGES Fortran
  VERSION 0.1.0)

include(FetchContent)
include(GNUInstallDirs)

option(FRG_ENABLE_TESTING "Build the fragmenter's unit tests" ON)
option(FRG_WITH_TBLITE "Compute bond orders and charges with GFN2-xTB" OFF)

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

if(NOT TARGET pic::pic)
  set(PIC_ENABLE_TESTING
      OFF
      CACHE BOOL "" FORCE)
  FetchContent_Declare(
    pic
    GIT_REPOSITORY "https://github.com/JorgeG94/pic/"
    GIT_TAG "v0.9.2")
  FetchContent_MakeAvailable(pic)
  if(NOT TARGET pic::pic)
    add_library(pic::pic ALIAS pic)
  endif()
endif()

# One of two files provides the module frg_xtb: the real one, or a twin that
# refuses by name.
if(FRG_WITH_TBLITE)
  if(NOT TARGET tblite::tblite)
    set(WITH_TESTS
        OFF
        CACHE BOOL "" FORCE)
    FetchContent_Declare(
      tblite
      GIT_REPOSITORY "https://github.com/tblite/tblite"
      GIT_TAG "v0.6.0")
    FetchContent_MakeAvailable(tblite)
    if(NOT TARGET tblite::tblite)
      add_library(tblite::tblite ALIAS tblite-lib)
    endif()
  endif()
  set(FRG_XTB_SOURCE src/frg_xtb_tblite.f90)
else()
  set(FRG_XTB_SOURCE src/frg_xtb_stub.f90)
endif()

add_library(
  frg STATIC
  ${FRG_XTB_SOURCE}
  src/frg_bonding.f90
  src/frg_disjoint_set.f90
  src/frg_elements.f90
  src/frg_fragmenter.f90
  src/frg_output.f90
  src/frg_partition.f90
  src/frg_paths.f90
  src/frg_spatial.f90
  src/frg_structure.f90)
set_target_properties(frg PROPERTIES Fortran_MODULE_DIRECTORY
                                     "${CMAKE_CURRENT_BINARY_DIR}/modules")
target_include_directories(frg PUBLIC "${CMAKE_CURRENT_BINARY_DIR}/modules")
target_link_libraries(frg PUBLIC pic::pic)
if(FRG_WITH_TBLITE)
  target_link_libraries(frg PUBLIC tblite::tblite)
endif()

add_executable(mqc-fragmenter app/main.f90)
target_link_libraries(mqc-fragmenter PRIVATE frg)
install(TARGETS mqc-fragmenter RUNTIME DESTINATION "${CMAKE_INSTALL_BINDIR}")

if(FRG_ENABLE_TESTING)
  enable_testing()
  add_subdirectory(test)
endif()
