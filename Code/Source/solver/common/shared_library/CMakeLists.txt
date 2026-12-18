file(GLOB_RECURSE SVMP_SHARED_LIBRARY_FILES CONFIGURE_DEPENDS
  "${CMAKE_CURRENT_SOURCE_DIR}/include/*.h"
  "${CMAKE_CURRENT_SOURCE_DIR}/src/*.cpp"
)

add_library(svmp_shared_library OBJECT
  ${SVMP_SHARED_LIBRARY_FILES}
)

target_compile_features(svmp_shared_library PUBLIC cxx_std_20)

target_include_directories(svmp_shared_library PUBLIC
  ${CMAKE_CURRENT_SOURCE_DIR}/include
)

target_link_libraries(svmp_shared_library PUBLIC
  svmp_core
  ${CMAKE_DL_LIBS}
)
