cmake_minimum_required(VERSION 3.10)
project(chapro_wasm C)

set(CMAKE_C_STANDARD 99)
set(CMAKE_C_STANDARD_REQUIRED ON)

set(CHAPRO_SOURCES
    ../cha_core.c ../cha_scale.c ../db.c ../fft.c ../rfft.c
    ../agc_prepare.c ../agc_process.c
    ../cfirfb_prepare.c ../cfirfb_process.c
    ../firfb_prepare.c ../firfb_process.c
    ../iirfb_design.c ../iirfb_prepare.c ../iirfb_process.c
    ../ciirfb_design.c ../ciirfb_prepare.c ../ciirfb_process.c
    ../dciirfb_prepare.c ../dciirfb_process.c
    ../afc_prepare.c ../afc_filters.c ../afc_process.c
    ../nfc_prepare.c ../nfc_process.c
    ../sha_prepare.c ../sha_process.c
    ../icmp_prepare.c ../icmp_process.c
)

add_executable(chapro_wasm ${CHAPRO_SOURCES} main.c)
set_target_properties(chapro_wasm PROPERTIES OUTPUT_NAME "chapro")

target_include_directories(chapro_wasm PRIVATE ../)

# Emscripten specific link options
target_link_options(chapro_wasm PRIVATE
    "-s" "EXPORTED_FUNCTIONS=['_cha_version','_wasm_process_icmp','_wasm_process_wdrc','_malloc','_free']"
    "-s" "EXPORTED_RUNTIME_METHODS=['ccall','cwrap','HEAPF32']"
    "-s" "MODULARIZE=1"
    "-s" "EXPORT_NAME='createChapro'"
    "-s" "ALLOW_MEMORY_GROWTH=1"
)
