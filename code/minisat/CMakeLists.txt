file(GLOB_RECURSE MINISAT RELATIVE ${CMAKE_CURRENT_SOURCE_DIR} **)

set (CMAKE_BUILD_TYPE Release)
SET(CMAKE_CXX_FLAGS  "${CMAKE_CXX_FLAGS} -O3")

add_library (minisat ${MINISAT})

set_target_properties(minisat PROPERTIES LINKER_LANGUAGE CXX)
target_include_directories (minisat PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
