file(GLOB_RECURSE CADICAL RELATIVE ${CMAKE_CURRENT_SOURCE_DIR} "*.cpp" "*.c")
add_library (cadical ${CADICAL})


add_definitions(-DVERSIONC="3.0.0")
add_definitions(-DNBUILD)
add_definitions(-DQUIET)
#add_definitions(-DNCONTRACTS)
#add_definitions(-DNTRACING)
#add_definitions(-DLOGGING)
add_definitions(-DNCLOSEFROM)

SET(CMAKE_CXX_FLAGS  "${CMAKE_CXX_FLAGS} -O3")

set_target_properties(cadical PROPERTIES LINKER_LANGUAGE CXX)
target_include_directories (cadical PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})