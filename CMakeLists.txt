cmake_minimum_required(VERSION 3.10)
project(chapro C)

set(CMAKE_C_STANDARD 99)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)

# Source files for the CHAPRO library
set(CHAPRO_SOURCES
    cha_core.c cha_scale.c db.c fft.c rfft.c
    agc_prepare.c agc_process.c
    cfirfb_prepare.c cfirfb_process.c
    firfb_prepare.c firfb_process.c
    iirfb_design.c iirfb_prepare.c iirfb_process.c
    ciirfb_design.c ciirfb_prepare.c ciirfb_process.c
    dciirfb_prepare.c dciirfb_process.c
    afc_prepare.c afc_filters.c afc_process.c
    nfc_prepare.c nfc_process.c
    sha_prepare.c sha_process.c
    icmp_prepare.c icmp_process.c
)

# Build both static and shared libraries
add_library(chapro_static STATIC ${CHAPRO_SOURCES})
if(WIN32)
    add_library(chapro SHARED ${CHAPRO_SOURCES} chapro.def)
else()
    add_library(chapro SHARED ${CHAPRO_SOURCES})
    set_target_properties(chapro_static PROPERTIES OUTPUT_NAME chapro)
endif()

# Strict warning flags on core library targets
if(MSVC)
    target_compile_definitions(chapro_static PRIVATE _CRT_SECURE_NO_WARNINGS)
    target_compile_definitions(chapro PRIVATE _CRT_SECURE_NO_WARNINGS)
    target_compile_options(chapro_static PRIVATE /W3)
    target_compile_options(chapro PRIVATE /W3)
else()
    target_compile_options(chapro_static PRIVATE -Wall -Wextra)
    target_compile_options(chapro PRIVATE -Wall -Wextra)
endif()

# Find dependencies: math, zlib, sigpro, arsc
find_library(M_LIB m)
find_library(Z_LIB z)
find_library(SIGPRO_LIB sigpro HINTS /usr/local/lib)
find_library(ARSC_LIB arsc HINTS /usr/local/lib)

# Try to find headers
find_path(SIGPRO_INCLUDE_DIR sigpro.h HINTS /usr/local/include)
find_path(ARSC_INCLUDE_DIR arsclib.h HINTS /usr/local/include)

# Include directories
target_include_directories(chapro_static PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
    $<INSTALL_INTERFACE:include>
)
target_include_directories(chapro PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
    $<INSTALL_INTERFACE:include>
)

# Core library dependencies (no external sigpro/arsc required)
set(CHAPRO_CORE_DEPS "")
if(M_LIB)
    list(APPEND CHAPRO_CORE_DEPS ${M_LIB})
endif()

target_link_libraries(chapro_static PUBLIC ${CHAPRO_CORE_DEPS})
target_link_libraries(chapro PUBLIC ${CHAPRO_CORE_DEPS})

# Optional external dependencies for full test suite
set(CHAPRO_TEST_DEPS ${CHAPRO_CORE_DEPS})
if(Z_LIB)
    list(APPEND CHAPRO_TEST_DEPS ${Z_LIB})
endif()
if(SIGPRO_LIB)
    list(APPEND CHAPRO_TEST_DEPS ${SIGPRO_LIB})
endif()
if(ARSC_LIB)
    list(APPEND CHAPRO_TEST_DEPS ${ARSC_LIB})
endif()

# Testing and examples
include(CTest)
if(BUILD_TESTING)
    # Standalone examples / verification tests (zero external deps)
    foreach(example_name icmp_demo chapro_suite)
        add_executable(${example_name} examples/${example_name}.c)
        target_link_libraries(${example_name} PRIVATE chapro_static)
        if(MSVC)
            target_compile_definitions(${example_name} PRIVATE _CRT_SECURE_NO_WARNINGS)
            target_compile_options(${example_name} PRIVATE /W3)
        else()
            target_compile_options(${example_name} PRIVATE -Wall -Wextra)
        endif()
        add_test(NAME ${example_name} COMMAND ${example_name})
    endforeach()

    # Full test programs requiring sigpro (and arsc for audio-device tests)
    if(SIGPRO_LIB AND SIGPRO_INCLUDE_DIR)
        set(SIGPRO_TEST_PGMS
            tst_cffa tst_cffio tst_ffa tst_ffio
            tst_cifa tst_cifio tst_ifa tst_ifio
        )
        set(ARSC_TEST_PGMS
            tst_cffsc tst_ffsc tst_cifsc tst_ifsc
            tst_gha tst_nfc tst_sha gha_demo opt_afc
        )

        set(ENABLED_TEST_PGMS ${SIGPRO_TEST_PGMS})
        if(ARSC_LIB AND ARSC_INCLUDE_DIR)
            list(APPEND ENABLED_TEST_PGMS ${ARSC_TEST_PGMS})
        else()
            message(STATUS "ARSC not found; skipping audio-device test targets (core library and standalone examples still build).")
        endif()

        foreach(test_name ${ENABLED_TEST_PGMS})
            if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/${test_name}.c")
                add_executable(${test_name} ${test_name}.c)
                target_include_directories(${test_name} PRIVATE ${SIGPRO_INCLUDE_DIR})
                if(ARSC_INCLUDE_DIR)
                    target_include_directories(${test_name} PRIVATE ${ARSC_INCLUDE_DIR})
                endif()
                target_link_libraries(${test_name} PRIVATE chapro_static ${CHAPRO_TEST_DEPS})
                if(APPLE)
                    target_link_libraries(${test_name} PRIVATE "-framework CoreServices" "-framework CoreAudio" "-framework AudioUnit" "-framework AudioToolbox")
                elseif(UNIX AND NOT APPLE)
                    target_link_libraries(${test_name} PRIVATE asound)
                endif()
                add_test(
                    NAME ${test_name}
                    COMMAND ${test_name}
                    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
                )
            endif()
        endforeach()
    else()
        message(STATUS "SigPro not found; building core CHAPRO library and standalone examples only.")
    endif()
endif()

# Install rules
include(GNUInstallDirs)
install(TARGETS chapro chapro_static
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
)
install(FILES chapro.h DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
