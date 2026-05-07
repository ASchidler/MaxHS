SET(CMAKE_CXX_FLAGS  "${CMAKE_CXX_FLAGS} -Wall -O3")
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY "../../")
set(maxhs_sources
        core/assumptions.cc core/bvars.cc core/graph.cc core/lslnssolver.cc core/maxhs.cc
        core/maxsolver.cc core/sortnet.cc core/summanager.cc core/wcnf.cc core/maxsolvertypes.h
        ifaces/cadicalsatsolver.cc ifaces/greedysolver.cc ifaces/muser.cc ifaces/satsolver.cc ifaces/optimizer.cc
        utils/hash.cc utils/io.cc utils/options.cc utils/params.cc utils/zfstream.cc
)

set(maxhs_link cadical glucose minisat maxpre2 z)

if (USE_STATIC)
    set(CMAKE_FIND_LIBRARY_SUFFIXES .a)
endif ()

if (USE_GLUCOSE)
    add_definitions(-DGLUCOSE)
endif ()

if(USE_SCIP)
    set(maxhs_link ${maxhs_link} scip mpfr gmp)
    if (USE_STATIC)
        set(maxhs_link ${maxhs_link} soplex readline termcap m mp)
    endif ()
    set(maxhs_sources ${maxhs_sources} ifaces/scip.cc)
    add_definitions(-DWITH_SCIP)
    message(STATUS "Added SCIP")
    if(USE_SCIP_EXACT)
        set(maxhs_sources ${maxhs_sources} ifaces/scip_exact.cc)
        add_definitions(-DWITH_SCIP_EXACT)
        message(STATUS "Added SCIP Exact")
    endif ()
endif ()


if(USE_CPLEX)
    set(maxhs_link ${maxhs_link} cplex)
    if (USE_STATIC)
        SET(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -DIL_STD -z muldefs")
        set(maxhs_link ${maxhs_link} pthread dl)
    endif ()
    set(maxhs_sources ${maxhs_sources} ifaces/cplex.cc)
    add_definitions(-DWITH_CPLEX)
    message(STATUS "Added CPLEX")
endif()

add_executable(maxhs ${maxhs_sources})
target_link_libraries(maxhs LINK_PUBLIC ${maxhs_link})
