cmake_minimum_required(VERSION 3.10)
project(GlauberModel CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Find root-config
find_program(ROOT_CONFIG root-config REQUIRED)
execute_process(COMMAND ${ROOT_CONFIG} --cflags OUTPUT_VARIABLE ROOT_CFLAGS OUTPUT_STRIP_TRAILING_WHITESPACE)
execute_process(COMMAND ${ROOT_CONFIG} --libs OUTPUT_VARIABLE ROOT_LIBS OUTPUT_STRIP_TRAILING_WHITESPACE)
execute_process(COMMAND ${ROOT_CONFIG} --incdir OUTPUT_VARIABLE ROOT_INCDIR OUTPUT_STRIP_TRAILING_WHITESPACE)
execute_process(COMMAND ${ROOT_CONFIG} --libdir OUTPUT_VARIABLE ROOT_LIBDIR OUTPUT_STRIP_TRAILING_WHITESPACE)

# rootcling is alongside root-config
get_filename_component(ROOT_BIN_DIR ${ROOT_CONFIG} DIRECTORY)
find_program(ROOTCLING rootcling HINTS ${ROOT_BIN_DIR})

# Collect .so files for dictionary generation (used via LD_LIBRARY_PATH)
file(GLOB ROOT_SO_FILES "${ROOT_LIBDIR}/lib*.so")

# Generate ROOT dictionary for GlauberEvent
set(GLAUBER_DICT ${CMAKE_CURRENT_BINARY_DIR}/GlauberEvent_dict.cxx)
add_custom_command(
    OUTPUT ${GLAUBER_DICT}
    COMMAND ${ROOTCLING} -f ${GLAUBER_DICT} ${ROOT_CFLAGS} inc/GlauberEvent.h
    DEPENDS inc/GlauberEvent.h
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
    COMMENT "Generating ROOT dictionary for GlauberEvent"
)

# Shared library: libGlauberEvent.so
add_library(GlauberEvent SHARED
    src/GlauberEvent.cxx
    ${GLAUBER_DICT}
)
target_include_directories(GlauberEvent PRIVATE ${CMAKE_CURRENT_SOURCE_DIR} ${ROOT_INCDIR})
target_link_libraries(GlauberEvent PUBLIC ${ROOT_LIBS})

# Executables
add_executable(run_glauber_simulation src/RunGlauberSimulation.cxx)
target_include_directories(run_glauber_simulation PRIVATE ${CMAKE_CURRENT_SOURCE_DIR} ${ROOT_INCDIR})
target_link_libraries(run_glauber_simulation PRIVATE GlauberEvent)

add_executable(run_data_fitting src/RunDataFitting.cxx)
target_include_directories(run_data_fitting PRIVATE ${CMAKE_CURRENT_SOURCE_DIR} ${ROOT_INCDIR})
target_link_libraries(run_data_fitting PRIVATE GlauberEvent)

add_executable(run_hardness_data_fitting src/RunHardnessDataFitting.cxx)
target_include_directories(run_hardness_data_fitting PRIVATE ${CMAKE_CURRENT_SOURCE_DIR} ${ROOT_INCDIR})
target_link_libraries(run_hardness_data_fitting PRIVATE GlauberEvent)
