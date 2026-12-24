if(NOT TARGET test-drive::test-drive)
  FetchContent_Declare(
    test-drive
    GIT_REPOSITORY "https://github.com/fortran-lang/test-drive"
    GIT_TAG "v0.6.1")
  FetchContent_MakeAvailable(test-drive)
  if(NOT TARGET test-drive::test-drive)
    add_library(test-drive::test-drive ALIAS test-drive-lib)
  endif()
endif()

add_executable(test_frg test_frg.f90)
target_link_libraries(test_frg PRIVATE frg test-drive::test-drive)
add_test(NAME frg/all COMMAND test_frg)
