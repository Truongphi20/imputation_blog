cmake_minimum_required(VERSION 3.14)
project(GLIMPSE2)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# Set Policy
cmake_policy(SET CMP0167 NEW)

# Set HTS path
set(HTS_INCLUDE_DIR /usr/include)
set(HTS_LIB /usr/lib/x86_64-linux-gnu/libhts.so)

# Find libraries
find_package(Boost REQUIRED COMPONENTS serialization program_options iostreams regex)
find_package(ZLIB REQUIRED)
find_package(Threads REQUIRED)

# Create Version packages
add_library(Version_tools INTERFACE)
target_include_directories(Version_tools INTERFACE ${CMAKE_CURRENT_BINARY_DIR}/versions)

set(COMMIT_ID "867113849925f3100bf8ff125e2b9eb1eff51b37")
set(COMMIT_DATE "2026-07-01")

#########################################################
# BUILD CHUNK

# Find all source files for chunk executable
file(GLOB_RECURSE CHUNK_SOURCES "GLIMPSE/chunk/src/*.cpp")

add_executable(glimpse2_chunk ${CHUNK_SOURCES})

# Include directories
target_include_directories(glimpse2_chunk PRIVATE
    GLIMPSE/chunk/src
    GLIMPSE/chunk/src/chunker
    GLIMPSE/chunk/src/io
    GLIMPSE/chunk/src/utils
    ${HTS_INCLUDE_DIR}
    ${Boost_INCLUDE_DIRS}
    ${ZLIB_INCLUDE_DIRS}
    GLIMPSE/versions
)

# Link libraries
target_link_libraries(glimpse2_chunk PRIVATE
    ${HTS_LIB}
    Boost::serialization
    Boost::program_options
    Boost::iostreams
    Boost::regex
    ZLIB::ZLIB
    Threads::Threads
    Version_tools
)

# Define version details and commit macros for the target
target_compile_definitions(glimpse2_chunk PRIVATE
__COMMIT_ID__="${COMMIT_ID}"
__COMMIT_DATE__="${COMMIT_DATE}"
)

#########################################################
# BUILD CONCORDANCE

# Find all source files for chunk executable
file(GLOB_RECURSE CONCORDANCE_SOURCES "GLIMPSE/concordance/src/*.cpp")

add_executable(glimpse2_concordance ${CONCORDANCE_SOURCES})

# Include directories
target_include_directories(glimpse2_concordance PRIVATE
    GLIMPSE/concordance/src
    ${HTS_INCLUDE_DIR}
    ${Boost_INCLUDE_DIRS}
    ${ZLIB_INCLUDE_DIRS}
    GLIMPSE/versions
)

# Link libraries
target_link_libraries(glimpse2_concordance PRIVATE
    ${HTS_LIB}
    Boost::serialization
    Boost::program_options
    Boost::iostreams
    Boost::regex
    ZLIB::ZLIB
    Threads::Threads
    Version_tools
)

# Define version details and commit macros for the target
target_compile_definitions(glimpse2_concordance PRIVATE
__COMMIT_ID__="${COMMIT_ID}"
__COMMIT_DATE__="${COMMIT_DATE}"
)

#########################################################
# BUILD LIGATE

# Find all source files for chunk executable
file(GLOB_RECURSE LIGATE_SOURCES "GLIMPSE/ligate/src/*.cpp")

add_executable(glimpse2_ligate ${LIGATE_SOURCES})

# Include directories
target_include_directories(glimpse2_ligate PRIVATE
    GLIMPSE/ligate/src
    ${HTS_INCLUDE_DIR}
    ${Boost_INCLUDE_DIRS}
    ${ZLIB_INCLUDE_DIRS}
    GLIMPSE/versions
)

# Link libraries
target_link_libraries(glimpse2_ligate PRIVATE
    ${HTS_LIB}
    Boost::serialization
    Boost::program_options
    Boost::iostreams
    Boost::regex
    ZLIB::ZLIB
    Threads::Threads
    Version_tools
)

# Define version details and commit macros for the target
target_compile_definitions(glimpse2_ligate PRIVATE
__COMMIT_ID__="${COMMIT_ID}"
__COMMIT_DATE__="${COMMIT_DATE}"
)

#########################################################
# BUILD PHASE

# Find all source files for chunk executable
file(GLOB_RECURSE PHASE_SOURCES "GLIMPSE/phase/src/*.cpp")

add_executable(glimpse2_phase ${PHASE_SOURCES})

# Include directories
target_include_directories(glimpse2_phase PRIVATE
    GLIMPSE/phase/src
    GLIMPSE/third_party/simde
    ${HTS_INCLUDE_DIR}
    ${Boost_INCLUDE_DIRS}
    ${ZLIB_INCLUDE_DIRS}
    GLIMPSE/versions
)

# Link libraries
target_link_libraries(glimpse2_phase PRIVATE
    ${HTS_LIB}
    Boost::serialization
    Boost::program_options
    Boost::iostreams
    Boost::regex
    ZLIB::ZLIB
    Threads::Threads
    Version_tools
)

# Define version details and commit macros for the target
target_compile_definitions(glimpse2_phase PRIVATE
__COMMIT_ID__="${COMMIT_ID}"
__COMMIT_DATE__="${COMMIT_DATE}"
)

target_compile_options(glimpse2_phase PRIVATE -Wno-ignored-attributes)

#########################################################
# BUILD SPLIT_REF

# Find all source files for chunk executable
file(GLOB_RECURSE SPLIT_REF_SOURCES "GLIMPSE/split_reference/src/*.cpp")

add_executable(glimpse2_split_reference ${SPLIT_REF_SOURCES})

# Include directories
target_include_directories(glimpse2_split_reference PRIVATE
    GLIMPSE/split_reference/src
    ${HTS_INCLUDE_DIR}
    ${Boost_INCLUDE_DIRS}
    ${ZLIB_INCLUDE_DIRS}
    GLIMPSE/versions
)

# Link libraries
target_link_libraries(glimpse2_split_reference PRIVATE
    ${HTS_LIB}
    Boost::serialization
    Boost::program_options
    Boost::iostreams
    Boost::regex
    ZLIB::ZLIB
    Threads::Threads
    Version_tools
)

# Define version details and commit macros for the target
target_compile_definitions(glimpse2_split_reference PRIVATE
__COMMIT_ID__="${COMMIT_ID}"
__COMMIT_DATE__="${COMMIT_DATE}"
)
