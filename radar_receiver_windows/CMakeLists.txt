# Radar receiver: processes the DDC output that the MATLAB simulator streams
# over UDP (DBF, matched filter, MTI, Doppler, 2-D CFAR, plot extraction),
# with an optional Qt PPI and an optional serial output of the detections.
# CMake 3.21: C_STANDARD 11 gives MSVC /std:c11 (needed for 'restrict').
cmake_minimum_required(VERSION 3.21)
project(radar_receiver LANGUAGES C)   # Windows project (radar_receiver_windows)

option(RADAR_WITH_QT     "Build the Qt PPI display (Qt 6 or Qt 5 Widgets)" ON)
option(RADAR_OPENMP      "Use OpenMP threads"                              ON)
option(RADAR_NATIVE      "Optimise for the CPU of the build machine"       ON)
option(RADAR_BUILD_TESTS "Build the unit tests (ctest)"                    ON)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

set(CMAKE_C_STANDARD 11)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_C_EXTENSIONS OFF)

# Default Qt location on Windows; appended, so -DCMAKE_PREFIX_PATH=<Qt> still wins
list(APPEND CMAKE_PREFIX_PATH "C:/Qt/6.12.0/mingw_64")

# Compiler flags. No -ffast-math: the elevation of a plot is NaN without
# beamforming and the processing relies on IEEE behaviour.
include(CheckCCompilerFlag)
if(MSVC)
    add_compile_options(/W3 /fp:precise)
    string(APPEND CMAKE_C_FLAGS_RELEASE " /O2")
    if(RADAR_NATIVE)
        # MSVC has no "native": AVX2 (every Intel Core CPU since 2013)
        add_compile_options(/arch:AVX2)
    endif()
    add_compile_definitions(_CRT_SECURE_NO_WARNINGS)
else()
    add_compile_options(-Wall -Wextra -fno-math-errno)
    set(CMAKE_C_FLAGS_RELEASE "-O3 -DNDEBUG")
    set(CMAKE_CXX_FLAGS_RELEASE "-O2 -DNDEBUG")
    if(RADAR_NATIVE)
        check_c_compiler_flag(-march=native RADAR_HAS_MARCH_NATIVE)
        if(RADAR_HAS_MARCH_NATIVE)
            add_compile_options(-march=native)
        else()
            message(STATUS "The compiler does not accept -march=native: generic optimisation")
        endif()
    endif()
endif()

# ---------------------------------------------------------------------------
# Processing library
# ---------------------------------------------------------------------------
add_library(radar_core STATIC
    src/config.c
    src/fft.c
    src/extractor.c
    src/subpulse_input.c
    src/dbf.c
    src/sidelobe_canceller.c
    src/range_processing.c
    src/cpi_buffer.c
    src/mti.c
    src/doppler.c
    src/cfar.c
    src/pruning.c
    src/detection_reports.c
    src/peak_interpolation.c
    src/display_taps.c
    src/tracker.c
    src/tracker_ekf.c
    src/tracker_pmbm.c
    src/tracker_tomht.c
    src/processor.c
    src/udp_input.c
    src/board_link.c
    src/serial_out.c
    src/platform.c
    src/input_thread.c
    src/video.c
    src/logger.c
    src/params_mat.c
    tools/mat_write.c
)
target_include_directories(radar_core PUBLIC src)
target_include_directories(radar_core PRIVATE tools)       # mat_write.h (the log files)

if(RADAR_OPENMP)
    find_package(OpenMP COMPONENTS C)
    if(OpenMP_C_FOUND)
        target_link_libraries(radar_core PUBLIC OpenMP::OpenMP_C)
        # OpenMP::OpenMP_C only adds -fopenmp at link time when the C linker
        # is used ($<LINK_LANGUAGE:C>). Programs that also link the Qt PPI use
        # the C++ linker, so pass the flag for that case too; otherwise GCC /
        # MinGW gives "undefined reference to GOMP_parallel, omp_get_num_threads".
        if(NOT MSVC AND OpenMP_C_FLAGS)
            target_link_options(radar_core INTERFACE
                "$<$<LINK_LANGUAGE:CXX>:${OpenMP_C_FLAGS}>")
        endif()
    else()
        message(WARNING "OpenMP not found: the receiver runs single-threaded")
    endif()
endif()
if(NOT OpenMP_C_FOUND AND NOT MSVC)
    target_compile_options(radar_core PRIVATE -Wno-unknown-pragmas)   # the omp pragmas are ignored
endif()
find_package(Threads REQUIRED)
target_link_libraries(radar_core PUBLIC Threads::Threads)
if(WIN32)
    target_link_libraries(radar_core PUBLIC ws2_32)
else()
    target_link_libraries(radar_core PUBLIC m)
endif()

# ---------------------------------------------------------------------------
# Optional Qt PPI
# ---------------------------------------------------------------------------
set(RADAR_QT_FOUND OFF)
if(RADAR_WITH_QT)
    # Qt's CMake packages need C++ enabled before they are searched
    include(CheckLanguage)
    check_language(CXX)
    if(CMAKE_CXX_COMPILER)
        enable_language(CXX)
        set(CMAKE_CXX_STANDARD 17)
        set(CMAKE_CXX_STANDARD_REQUIRED ON)
        find_package(QT NAMES Qt6 Qt5 COMPONENTS Widgets QUIET)
    else()
        message(WARNING "No C++ compiler: building without the PPI display")
    endif()
    if(QT_FOUND AND QT_VERSION VERSION_LESS 5.12)
        message(WARNING "Qt ${QT_VERSION} is too old (5.12 or newer is needed): building without the PPI display")
        set(QT_FOUND OFF)
    endif()
    if(QT_FOUND)
        find_package(Qt${QT_VERSION_MAJOR} COMPONENTS Widgets REQUIRED)
        find_package(Threads REQUIRED)
        add_library(radar_ppi STATIC src/ppi_qt.cpp src/ppi.qrc)          # ppi.qrc: the program icon
        set_target_properties(radar_ppi PROPERTIES AUTOMOC ON AUTORCC ON)
        target_include_directories(radar_ppi PUBLIC src)
        target_link_libraries(radar_ppi PUBLIC Qt${QT_VERSION_MAJOR}::Widgets Threads::Threads)
        set(RADAR_QT_FOUND ON)
        message(STATUS "PPI display: Qt ${QT_VERSION}")
    else()
        message(WARNING "Qt Widgets not found: building without the PPI display")
    endif()
endif()

# ---------------------------------------------------------------------------
# Receiver program
# ---------------------------------------------------------------------------
add_executable(radar_receiver src/main.c)
if(WIN32)                                   # the program icon of radar_receiver.exe (Explorer, taskbar)
    enable_language(RC)
    target_sources(radar_receiver PRIVATE src/radar_receiver.rc)
endif()
target_link_libraries(radar_receiver PRIVATE radar_core radar_board)
target_compile_definitions(radar_receiver PRIVATE RADAR_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")   # ../radar_config.m
if(RADAR_QT_FOUND)
    target_compile_definitions(radar_receiver PRIVATE RADAR_WITH_QT)
    target_link_libraries(radar_receiver PRIVATE radar_ppi)
    # The C main program links with the C++ PPI library.
    set_target_properties(radar_receiver PROPERTIES LINKER_LANGUAGE CXX)
endif()

# Reading the DDC files of the simulator (ddc_<n>.mat) and its input files
# (inputs/*.mat). Compressed MAT-files (save -v7) are inflated with zlib when
# it is found, else with the built-in inflate of mat_file.c (a little slower).
add_library(radar_ddc_files STATIC tools/mat_file.c tools/ddc_files.c)
target_include_directories(radar_ddc_files PUBLIC tools)
find_package(ZLIB QUIET)
if(ZLIB_FOUND)
    target_compile_definitions(radar_ddc_files PRIVATE RADAR_HAVE_ZLIB)
    target_link_libraries(radar_ddc_files PRIVATE ZLIB::ZLIB)
    message(STATUS "DDC files: -v6 and compressed -v7 MAT-files (zlib)")
else()
    message(STATUS "zlib not found: compressed -v7 MAT-files are read with the built-in inflate")
endif()
if(NOT WIN32)
    target_link_libraries(radar_ddc_files PUBLIC m)
endif()

# Radar Settings of the PPI: the settings of the radar modes from radar_config.m (mfile.c), the
# receiver configuration of a new mode built at run time (export_config.c as a library) and the
# board control thread (board_control.c)
add_library(radar_board STATIC src/board_control.c src/radar_settings.c tools/export_config.c tools/mfile.c)
target_include_directories(radar_board PUBLIC src tools)
target_compile_definitions(radar_board PRIVATE RADAR_EXPORT_LIBRARY)
target_link_libraries(radar_board PUBLIC radar_core radar_ddc_files)
if(RADAR_QT_FOUND)
    target_link_libraries(radar_ppi PUBLIC radar_board)
endif()

# Sends the DDC files (ddc_<n>.mat) or a recorded stream (--record) over UDP
# with the real PRI timing
add_executable(radar_stream_send tools/stream_send.c tools/mfile.c)
target_compile_definitions(radar_stream_send PRIVATE RADAR_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
target_link_libraries(radar_stream_send PRIVATE radar_core radar_ddc_files)

# The receiver configuration from radar_config.m without MATLAB (the same file as
# export_receiver_config.m): a run configuration "radar_export_config" in CLion.
# Without arguments it reads ../radar_config.m and writes config/radar_config.bin
# of this project; see --help (--config-m, --out, --set "cfg.x = ...;").
add_executable(radar_export_config tools/export_config.c tools/mfile.c)
target_link_libraries(radar_export_config PRIVATE radar_ddc_files)
target_compile_definitions(radar_export_config PRIVATE RADAR_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
if(NOT WIN32)
    target_link_libraries(radar_export_config PRIVATE m)
endif()

# The DDC files of the simulator without MATLAB (as generate_ddc_files.m): a run
# configuration "radar_generate_ddc" in CLion. It reads ../radar_config.m (and its
# input files), simulates every active PRI up to the DDC output (targets, terrain
# clutter, leakage, STC, noise, ADC, fixed-point DDC; PRIs in parallel with OpenMP)
# and writes ddc_<n>.mat (and pulse_<n>.mat) as MATLAB does; see --help.
add_executable(radar_generate_ddc tools/generate_ddc.c tools/mfile.c tools/mat_write.c)
target_include_directories(radar_generate_ddc PRIVATE tools)
target_link_libraries(radar_generate_ddc PRIVATE radar_ddc_files)
target_compile_definitions(radar_generate_ddc PRIVATE RADAR_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
if(ZLIB_FOUND)
    target_compile_definitions(radar_generate_ddc PRIVATE RADAR_HAVE_ZLIB)   # -v7: compressed MAT-files
    target_link_libraries(radar_generate_ddc PRIVATE ZLIB::ZLIB)
endif()
if(RADAR_OPENMP AND OpenMP_C_FOUND)
    target_link_libraries(radar_generate_ddc PRIVATE OpenMP::OpenMP_C)
    # With the MinGW shipped with CLion the imported target can compile with
    # -fopenmp but leave it (and -lgomp) off the link line, giving "undefined
    # reference to GOMP_parallel / omp_get_wtime". Pass the flag explicitly.
    if(NOT MSVC AND OpenMP_C_FLAGS)
        target_link_options(radar_generate_ddc PRIVATE ${OpenMP_C_FLAGS})
    endif()
elseif(NOT MSVC)
    target_compile_options(radar_generate_ddc PRIVATE -Wno-unknown-pragmas)
endif()
if(NOT WIN32)
    target_link_libraries(radar_generate_ddc PRIVATE m)
endif()

# The simulator of radar_generate_ddc in real time: every PRI goes to the receiver over UDP at its
# PRI time (RDDC or VBDR), the board commands of the receiver change its mode and settings: a run
# configuration "radar_live_sim" in CLion (until Ctrl+C; see --help and README "radar_live_sim").
add_executable(radar_live_sim tools/generate_ddc.c)
target_include_directories(radar_live_sim PRIVATE tools src)
target_compile_definitions(radar_live_sim PRIVATE RADAR_LIVE_SIM RADAR_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
if(NOT WIN32)
    target_compile_definitions(radar_live_sim PRIVATE _POSIX_C_SOURCE=200809L)
endif()
target_link_libraries(radar_live_sim PRIVATE radar_board radar_ddc_files)
if(ZLIB_FOUND)
    target_compile_definitions(radar_live_sim PRIVATE RADAR_HAVE_ZLIB)
    target_link_libraries(radar_live_sim PRIVATE ZLIB::ZLIB)
endif()
if(RADAR_OPENMP AND OpenMP_C_FOUND)
    target_link_libraries(radar_live_sim PRIVATE OpenMP::OpenMP_C)
    if(NOT MSVC AND OpenMP_C_FLAGS)                 # (MinGW of CLion, see radar_generate_ddc)
        target_link_options(radar_live_sim PRIVATE ${OpenMP_C_FLAGS})
    endif()
endif()

# Processing time per block on synthetic PRIs (no network, display or console):
# radar_bench --config FILE [--threads N] [--thresholds DB,DB,...]
add_executable(radar_bench tools/bench_processor.c)
target_link_libraries(radar_bench PRIVATE radar_core)

# Windows: copy the Qt DLLs and plugins next to a program that uses the PPI,
# so it starts without Qt's bin folder on PATH.
function(radar_deploy_qt target)
    if(WIN32 AND RADAR_QT_FOUND)
        get_target_property(qmake Qt${QT_VERSION_MAJOR}::qmake IMPORTED_LOCATION)
        get_filename_component(qtBin "${qmake}" DIRECTORY)
        find_program(WINDEPLOYQT windeployqt HINTS "${qtBin}")
        if(WINDEPLOYQT)
            add_custom_command(TARGET ${target} POST_BUILD
                COMMAND "${WINDEPLOYQT}" --no-translations --no-compiler-runtime "$<TARGET_FILE:${target}>"
                COMMENT "windeployqt ${target}")
        else()
            message(WARNING "windeployqt not found: add Qt's bin folder to PATH to run ${target}")
        endif()
    endif()
endfunction()
radar_deploy_qt(radar_receiver)

# ---------------------------------------------------------------------------
# Tests
# ---------------------------------------------------------------------------
if(RADAR_BUILD_TESTS)
    enable_testing()

    add_executable(test_core tests/test_core.c)
    target_link_libraries(test_core PRIVATE radar_core)
    add_test(NAME core COMMAND test_core ${CMAKE_CURRENT_SOURCE_DIR}/config/radar_config.bin)
    # phase codes with mismatch filters (export_receiver_config.m, see README)
    add_test(NAME core_phasecode COMMAND test_core ${CMAKE_CURRENT_SOURCE_DIR}/config/radar_config_phasecode.bin)
    # one receive element (no DBF): four-step FFT matched filter, CFAR split into range chunks
    add_test(NAME core_1ch COMMAND test_core ${CMAKE_CURRENT_SOURCE_DIR}/config/radar_config_1ch.bin)

    # Compare the production detector with direct sums over its training cells.
    add_executable(test_cfar tests/test_cfar.c)
    target_link_libraries(test_cfar PRIVATE radar_core)
    add_test(NAME cfar COMMAND test_cfar ${CMAKE_CURRENT_SOURCE_DIR}/config/radar_config.bin)
    add_test(NAME cfar_1ch COMMAND test_cfar ${CMAKE_CURRENT_SOURCE_DIR}/config/radar_config_1ch.bin)

    # the same sources as the other CLion project of the receiver
    # (radar_receiver_windows <-> radar_receiver_linux), when it is there
    get_filename_component(RADAR_PROJECT_NAME "${CMAKE_CURRENT_SOURCE_DIR}" NAME)
    get_filename_component(RADAR_PARENT "${CMAKE_CURRENT_SOURCE_DIR}" DIRECTORY)
    if(RADAR_PROJECT_NAME STREQUAL "radar_receiver_windows")
        set(RADAR_SIBLING "${RADAR_PARENT}/radar_receiver_linux")
    else()
        set(RADAR_SIBLING "${RADAR_PARENT}/radar_receiver_windows")
    endif()
    if(EXISTS "${RADAR_SIBLING}/src")
        add_test(NAME same_sources COMMAND ${CMAKE_COMMAND} -DA=${CMAKE_CURRENT_SOURCE_DIR} -DB=${RADAR_SIBLING}
                 -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_same_sources.cmake)
    endif()

    add_executable(test_tracker tests/test_tracker.c)
    target_link_libraries(test_tracker PRIVATE radar_core)
    add_test(NAME tracker COMMAND test_tracker ${CMAKE_CURRENT_SOURCE_DIR}/config/radar_config.bin
             ${CMAKE_CURRENT_SOURCE_DIR}/config/radar_config_1ch.bin)

    add_executable(test_ddc_files tests/test_ddc_files.c)
    target_link_libraries(test_ddc_files PRIVATE radar_core radar_ddc_files)
    if(ZLIB_FOUND)
        target_compile_definitions(test_ddc_files PRIVATE RADAR_HAVE_ZLIB)   # writes compressed files
        target_link_libraries(test_ddc_files PRIVATE ZLIB::ZLIB)
    endif()
    add_test(NAME ddc_files COMMAND test_ddc_files)
    # the logging of the receiver (tab Controls, --log-dir): every block, read back
    add_test(NAME log_files COMMAND test_ddc_files --log ${CMAKE_CURRENT_SOURCE_DIR}/config/radar_config_1ch.bin)

    # radar_export_config: the MATLAB subset of its interpreter, and the export of
    # ../radar_config.m, processed by the core test
    add_executable(test_mfile tests/test_mfile.c tools/mfile.c)
    target_include_directories(test_mfile PRIVATE tools)
    if(NOT WIN32)
        target_link_libraries(test_mfile PRIVATE m)
    endif()
    add_test(NAME mfile COMMAND test_mfile)
    add_test(NAME export_config COMMAND radar_export_config --quiet
             --out ${CMAKE_CURRENT_BINARY_DIR}/radar_config_exported.bin)
    add_test(NAME core_exported COMMAND test_core ${CMAKE_CURRENT_BINARY_DIR}/radar_config_exported.bin)
    set_tests_properties(export_config PROPERTIES FIXTURES_SETUP exported_config)
    set_tests_properties(core_exported PROPERTIES FIXTURES_REQUIRED exported_config)
    # options of radar_config.m exported and processed: one sub-pulse off, the sub-pulses on their
    # own carriers with the clutter filter up to 50 km and a CPI of 96 pulses, the TOMHT tracker,
    # the scan-to-scan PRF, radar mode 1, radar mode 7 with only the long pulse, radar mode 2 (short pulse sent at
    # 11 us, receive windows set in the PRI), the Blackman Doppler window and "agility": stagger pair 3,
    # phase codes 2 / 4 and a manual DDC record (1820 samples from 0 us)
    foreach(variant IN ITEMS short_off long_off carriers tomht scan2scan lfm_mode mode7 mode2 blackman agility slc
                             ce nufft channels windows tvr_dual tvr_single)
        if(variant STREQUAL "short_off")
            set(stmt "cfg.wave.short.enable = false;")
        elseif(variant STREQUAL "long_off")
            set(stmt "cfg.wave.long.enable = false;")
        elseif(variant STREQUAL "carriers")
            set(stmt "cfg.wave.short.fc_Hz = 165e6; cfg.wave.long.fc_Hz = 175e6; cfg.mti.maxRange_m = 50e3; cfg.proc.cpiMode = 'manual'; cfg.proc.cpiLength = 96;")
        elseif(variant STREQUAL "tomht")
            set(stmt "cfg.track.method = 'tomht';")
        elseif(variant STREQUAL "scan2scan")
            # Keep exercising CPI length changes at a scan boundary even with manual mode defaults.
            set(stmt "cfg.prf.mode = 'scan2scan'; cfg.proc.cpiMode = 'auto';")
        elseif(variant STREQUAL "lfm_mode")
            # radar mode 1 (single LFM pulse) selected after radar_config.m
            set(stmt "cfg.modes.active = 1; cfg = apply_radar_mode(cfg);")
        elseif(variant STREQUAL "tvr_dual")
            set(stmt "cfg.udp.format = 'vbdr'; cfg.board.operationMode = 0;")
        elseif(variant STREQUAL "tvr_single")
            set(stmt "cfg.udp.format = 'vbdr'; cfg.modes.active = 1; cfg = apply_radar_mode(cfg);")
        elseif(variant STREQUAL "mode2")
            # radar mode 2: every setting of its mode file (timing, receive windows, processing)
            set(stmt "cfg.modes.active = 2; cfg = apply_radar_mode(cfg);")
        elseif(variant STREQUAL "blackman")
            set(stmt "cfg.proc.dopplerWindow = 'blackman';")
        elseif(variant STREQUAL "ce")
            # the censored CFAR (CE): its detector and the Pfa from the table of its statistic
            set(stmt "cfg.cfar.type = 'ce';")
        elseif(variant STREQUAL "nufft")
            # staggered PRF with the NUFFT Doppler processing (Chebyshev window of the non-uniform samples)
            set(stmt "cfg.prf.mode = 'staggered'; cfg.proc.staggerDoppler = 'nufft'; cfg.proc.nufft.window = 'chebyshev';")
        elseif(variant STREQUAL "channels")
            # 4 of the 48 elements in the DBF (a sub-array of elements 5 ... 8: not the first channels)
            set(stmt "cfg.rx.nChannelsUsedDbf = [5 6 7 8];")
        elseif(variant STREQUAL "slc")
            # DBF of the elements 1 ... 44, sidelobe canceller with the elements 45 ... 48
            set(stmt "cfg.rx.nChannelsUsedDbf = 1:44; cfg.rx.nChannelsUsedSlc = 45:48; cfg.slc.enable = true;")
        elseif(variant STREQUAL "windows")
            # LFM mode with a Kaiser range window and a Taylor Doppler window
            set(stmt "cfg.modes.active = 1; cfg = apply_radar_mode(cfg); cfg.proc.rangeWindow = 'kaiser'; cfg.proc.dopplerWindow = 'taylor';")
        elseif(variant STREQUAL "agility")
            set(stmt "cfg.prf.mode = 'staggered'; cfg.prf.staggerSet = 3; cfg.wave.short.codeIndex = 2; cfg.wave.long.codeIndex = 4; cfg.rx.manualDdc = true; cfg.rx.nDdc = 1820; cfg.rx.ddcT0_s = 0;")
        else()
            # mode7: the last of the 8 modes, with only the long pulse (the short one switched off)
            set(stmt "cfg.modes.available = [0 1 2 3 4 5 6 7]; cfg.modes.active = 7; cfg = apply_radar_mode(cfg); cfg.wave.short.enable = false;")
        endif()
        add_test(NAME export_${variant} COMMAND radar_export_config --quiet --set "${stmt}"
                 --out ${CMAKE_CURRENT_BINARY_DIR}/radar_config_${variant}.bin)
        add_test(NAME core_${variant} COMMAND test_core ${CMAKE_CURRENT_BINARY_DIR}/radar_config_${variant}.bin)
        set_tests_properties(export_${variant} PROPERTIES FIXTURES_SETUP exported_${variant})
        set_tests_properties(core_${variant} PROPERTIES FIXTURES_REQUIRED exported_${variant})
    endforeach()
    # The IMM weights and gates depend on dimension. Export both configurations.
    add_test(NAME export_tomht_2d COMMAND radar_export_config --quiet
             --set "cfg.track.method = 'tomht'; cfg.track.dim = '2d';"
             --out ${CMAKE_CURRENT_BINARY_DIR}/radar_config_tomht_2d.bin)
    set_tests_properties(export_tomht_2d PROPERTIES FIXTURES_SETUP exported_tomht_2d)
    add_test(NAME tracker_tomht COMMAND test_tracker ${CMAKE_CURRENT_BINARY_DIR}/radar_config_tomht.bin
             ${CMAKE_CURRENT_BINARY_DIR}/radar_config_tomht_2d.bin)
    set_tests_properties(tracker_tomht PROPERTIES FIXTURES_REQUIRED "exported_tomht;exported_tomht_2d")
    # radar_generate_ddc: a few PRIs of the default configuration (targets, terrain clutter,
    # noise), read back as DDC files
    add_test(NAME generate_ddc COMMAND radar_generate_ddc --quiet --no-raw --max-pulses 4
             --out ${CMAKE_CURRENT_BINARY_DIR}/generated_ddc --set "cfg.sim.sectors_deg = [42 43];")
    add_test(NAME generated_ddc_files COMMAND test_ddc_files ${CMAKE_CURRENT_BINARY_DIR}/generated_ddc 48)
    set_tests_properties(generate_ddc PROPERTIES FIXTURES_SETUP generated_ddc)
    set_tests_properties(generated_ddc_files PROPERTIES FIXTURES_REQUIRED generated_ddc)

    # The 2 MHz mode-0 record would truncate the long receive window at 4 MHz.
    add_test(NAME reject_short_ddc_record COMMAND radar_generate_ddc --quiet --no-raw --max-pulses 1
             --out ${CMAKE_CURRENT_BINARY_DIR}/short_ddc --set "cfg.ddc.outputRate_Hz = 4e6;")
    set_tests_properties(reject_short_ddc_record PROPERTIES
                         PASS_REGULAR_EXPRESSION "cfg.wave.long.rxEnd_s is after the last DDC sample")

    # Mode 1's 2240th DDC cell reaches the 1077 us gate edge. One sample less is too short.
    add_test(NAME reject_short_single_record COMMAND radar_export_config --quiet
             --set "cfg.modes.active = 1; cfg = apply_radar_mode(cfg); cfg.rx.nDdc = 2239;"
             --out ${CMAKE_CURRENT_BINARY_DIR}/short_single_record.bin)
    set_tests_properties(reject_short_single_record PROPERTIES PASS_REGULAR_EXPRESSION "after the last DDC sample")

    # A PRI ending one microsecond before the 25 us noise gate closes must be rejected.
    foreach(mode IN ITEMS 0 1)
        if(mode EQUAL 0)
            set(short_pri_us 1126)
        else()
            set(short_pri_us 1254)
        endif()
        set(stmt "cfg.modes.active = ${mode}; cfg = apply_radar_mode(cfg); cfg.udp.format = 'vbdr'; cfg.prf.pri_s = ${short_pri_us}e-6;")
        add_test(NAME reject_tvr_pri_${mode} COMMAND radar_export_config --quiet --set "${stmt}"
                 --out ${CMAKE_CURRENT_BINARY_DIR}/short_pri_${mode}.bin)
        set_tests_properties(reject_tvr_pri_${mode} PROPERTIES PASS_REGULAR_EXPRESSION "noise gate")
    endforeach()

    # the board commands and the Radar Settings (localhost, radar_config.m of this project)
    add_executable(test_board tests/test_board.c)
    target_link_libraries(test_board PRIVATE radar_board)
    add_test(NAME board COMMAND test_board ${CMAKE_CURRENT_SOURCE_DIR}/../radar_config.m)
    # radar_live_sim: a short run (fidelity fast, one element, no board) and a VBDR run of the full simulation
    add_test(NAME live_sim_fast COMMAND radar_live_sim --quiet --no-board --fidelity fast --max-pulses 300 --port 50471
             --set "cfg.ant.nElements = 1;" --set "cfg.clutter.enable = false;")
    add_test(NAME live_sim_vbdr COMMAND radar_live_sim --quiet --no-board --format vbdr --max-pulses 20 --speed 0.1 --port 50472
             --set "cfg.sim.sectors_deg = [0 1];" --set "cfg.ant.nElements = 1;")
    add_test(NAME live_sim_vbdr_single COMMAND radar_live_sim --quiet --no-board --fidelity fast --format vbdr
             --max-pulses 20 --port 50473 --set "cfg.modes.active = 1; cfg = apply_radar_mode(cfg); cfg.ant.nElements = 1;")
    add_executable(test_udp_input tests/test_udp_input.c)
    target_link_libraries(test_udp_input PRIVATE radar_core)
    add_test(NAME udp_input COMMAND test_udp_input)

    if(NOT WIN32)
        add_executable(test_serial tests/test_serial.c)
        target_link_libraries(test_serial PRIVATE radar_core)
        find_library(UTIL_LIBRARY util)
        if(UTIL_LIBRARY)
            target_link_libraries(test_serial PRIVATE ${UTIL_LIBRARY})
        endif()
        add_test(NAME serial COMMAND test_serial)
    endif()

    if(RADAR_QT_FOUND)
        add_executable(test_ppi tests/test_ppi.c)
        target_link_libraries(test_ppi PRIVATE radar_ppi)
        set_target_properties(test_ppi PROPERTIES LINKER_LANGUAGE CXX)
        add_test(NAME ppi COMMAND test_ppi ${CMAKE_CURRENT_BINARY_DIR}/ppi_test.png)
        set_tests_properties(ppi PROPERTIES ENVIRONMENT "QT_QPA_PLATFORM=offscreen")

        # interaction (mouse, wheel, keys): the test includes ppi_qt.cpp
        add_executable(test_ppi_interactive tests/test_ppi_interactive.cpp src/ppi.qrc)
        set_target_properties(test_ppi_interactive PROPERTIES AUTORCC ON)
        target_include_directories(test_ppi_interactive PRIVATE src)
        target_link_libraries(test_ppi_interactive PRIVATE Qt${QT_VERSION_MAJOR}::Widgets Threads::Threads radar_board)
        target_compile_definitions(test_ppi_interactive PRIVATE RADAR_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
        add_test(NAME ppi_interactive COMMAND test_ppi_interactive ${CMAKE_CURRENT_BINARY_DIR})
        set_tests_properties(ppi_interactive PROPERTIES ENVIRONMENT "QT_QPA_PLATFORM=offscreen")
        radar_deploy_qt(test_ppi_interactive)
        radar_deploy_qt(test_ppi)
    endif()
endif()
