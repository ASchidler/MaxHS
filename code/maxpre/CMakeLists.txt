#file(GLOB_RECURSE MAXPRE2 RELATIVE ${CMAKE_CURRENT_SOURCE_DIR} src/*.cpp)
#file(GLOB_RECURSE MAXPRE3 RELATIVE ${CMAKE_CURRENT_SOURCE_DIR} src/*.hpp)
set (CMAKE_CXX_STANDARD 11)

SET(CMAKE_CXX_FLAGS  "${CMAKE_CXX_FLAGS} -O3")

add_library (maxpre2 src/preprocessor.cpp src/inputreader.cpp src/outputreader.cpp src/preprocessedinstance.cpp src/trace.cpp src/utility.cpp src/probleminstance.cpp src/timer.cpp src/clause.cpp src/log.cpp src/AMSLEX.cpp src/touchedlist.cpp src/preprocessorinterface.cpp src/cardinalityconstraint.cpp src/satlikeinterface.cpp src/cpreprocessorinterface.cpp src/prooflogger.cpp)
add_subdirectory(src/satsolver/solvers/glucose3)

set_target_properties(maxpre2 PROPERTIES LINKER_LANGUAGE CXX)
target_include_directories (maxpre2 PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(maxpre2 LINK_PUBLIC glucose3lib)