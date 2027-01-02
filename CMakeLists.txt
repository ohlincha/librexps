cmake_minimum_required(VERSION 3.21)
project(LibreXPS VERSION 0.3.6 LANGUAGES CXX)
# LibreXPS: checks XPS peak fits (analysis only).  src/core: files + checks (Qt Core)
#   src/cli: librexps-cli    src/gui + src/app: the window (Qt Widgets)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_AUTOMOC ON)
find_package(Qt6 6.2 REQUIRED COMPONENTS Core Network Widgets)
add_compile_definitions(LIBREXPS_VERSION="${PROJECT_VERSION}")
if(MSVC)
  add_compile_options(/W4 /permissive- /utf-8)
  add_compile_definitions(NOMINMAX)
else()
  add_compile_options(-Wall -Wextra -ffp-contract=off)   # the same numbers on every processor
endif()
file(GLOB CORE_SOURCES CONFIGURE_DEPENDS src/core/*.cpp src/core/*.h)
add_library(xps_core STATIC ${CORE_SOURCES})
target_include_directories(xps_core PUBLIC src)
target_link_libraries(xps_core PUBLIC Qt6::Core)
add_executable(librexps-cli src/cli/main.cpp)
target_link_libraries(librexps-cli PRIVATE xps_core Qt6::Network)
file(GLOB GUI_SOURCES CONFIGURE_DEPENDS src/gui/*.cpp src/gui/*.h src/app/*.cpp src/app/*.h)
qt_add_executable(librexps WIN32 MACOSX_BUNDLE ${GUI_SOURCES})
target_link_libraries(librexps PRIVATE xps_core Qt6::Network Qt6::Widgets)
set_target_properties(librexps PROPERTIES OUTPUT_NAME LibreXPS)
qt_add_resources(librexps res PREFIX "/" BASE resources FILES resources/theme.qss resources/icon.png resources/help/problems.html
                 resources/fonts/Inter-Regular.ttf resources/fonts/Inter-Medium.ttf resources/fonts/Inter-SemiBold.ttf
                 resources/fonts/Inter-Bold.ttf resources/fonts/JetBrainsMono-Regular.ttf resources/fonts/JetBrainsMono-SemiBold.ttf)

# tests: the synthetic suite (Python + openpyxl) with every check also run through librexps-cli, reports compared
enable_testing()
add_executable(librexps-fittest tests/fit_test.cpp)   # peak fitting on synthetic spectra
target_compile_definitions(librexps-fittest PRIVATE SPECIES_TEST="${CMAKE_CURRENT_SOURCE_DIR}/tests/species_test.json")
target_link_libraries(librexps-fittest PRIVATE xps_core)
add_executable(librexps-filestest tests/files_test.cpp)   # reading the measurement files: encodings, line ends, missing points
target_link_libraries(librexps-filestest PRIVATE xps_core)
target_compile_definitions(librexps-filestest PRIVATE LINE_NAMES="${CMAKE_CURRENT_SOURCE_DIR}/tests/line_names.json")
add_test(NAME files-encoding COMMAND librexps-filestest encoding)
add_test(NAME files-step COMMAND librexps-filestest step)
add_test(NAME files-rounding COMMAND librexps-filestest rounding)
# a doublet's first line measured alone (Cu 2p3/2): its own factor in every at.%; one test per known fault
add_test(NAME single-a1-1-species-share COMMAND librexps-filestest single a1-1-species-share)
add_test(NAME single-a1-2-whole-factor-file COMMAND librexps-filestest single a1-2-whole-factor-file)
add_test(NAME single-a1-3-table-comparison COMMAND librexps-filestest single a1-3-table-comparison)
add_test(NAME single-a1-5-mn-metal-pairs COMMAND librexps-filestest single a1-5-mn-metal-pairs)
add_test(NAME single-a1-6-compact-name COMMAND librexps-filestest single a1-6-compact-name)
add_test(NAME single-a2-1-user-whole-factor COMMAND librexps-filestest single a2-1-user-whole-factor)
add_test(NAME single-a2-2-edge-verdict COMMAND librexps-filestest single a2-2-edge-verdict)
add_test(NAME single-a2-6-two-lines COMMAND librexps-filestest single a2-6-two-lines)
add_test(NAME single-a2-7-species-present COMMAND librexps-filestest single a2-7-species-present)
add_test(NAME single-a2-8-factor-reference COMMAND librexps-filestest single a2-8-factor-reference)
add_test(NAME single-pre-user-single-factor COMMAND librexps-filestest single pre-user-single-factor)
add_test(NAME single-sf-2-first-factor-only COMMAND librexps-filestest single sf-2-first-factor-only)
add_test(NAME single-sf-3-as-035 COMMAND librexps-filestest single sf-3-as-035)
add_test(NAME single-sf-6-spacing COMMAND librexps-filestest single sf-6-spacing)
add_test(NAME single-sf-7-combined-name COMMAND librexps-filestest single sf-7-combined-name)
add_test(NAME single-sf-8-quoted-csv COMMAND librexps-filestest single sf-8-quoted-csv)
add_test(NAME single-sf-9-reference-said COMMAND librexps-filestest single sf-9-reference-said)
add_test(NAME single-r2-codex1-ni-other-line COMMAND librexps-filestest single r2-codex1-ni-other-line)
add_test(NAME single-r2-codex2-counted-once COMMAND librexps-filestest single r2-codex2-counted-once)
add_test(NAME single-r2-codex3-chemical-label COMMAND librexps-filestest single r2-codex3-chemical-label)
add_test(NAME single-r2-agy2-combined-row COMMAND librexps-filestest single r2-agy2-combined-row)
add_test(NAME single-r2-codex6-outside-table COMMAND librexps-filestest single r2-codex6-outside-table)
add_test(NAME single-r2-codex7-fraction-spaces COMMAND librexps-filestest single r2-codex7-fraction-spaces)
add_test(NAME single-r2-codex8-csv-multiline COMMAND librexps-filestest single r2-codex8-csv-multiline)
add_test(NAME single-r2-agy4-csv-space-quote COMMAND librexps-filestest single r2-agy4-csv-space-quote)
add_test(NAME single-r2-agy5-factor-column COMMAND librexps-filestest single r2-agy5-factor-column)
add_test(NAME single-r3-parser-table COMMAND librexps-filestest single r3-parser-table)
add_test(NAME single-r3-codex1-share-outside-table COMMAND librexps-filestest single r3-codex1-share-outside-table)
add_test(NAME single-r3-codex2-combined-rows COMMAND librexps-filestest single r3-codex2-combined-rows)
add_test(NAME single-r3-codex3-fraction-spelling COMMAND librexps-filestest single r3-codex3-fraction-spelling)
add_test(NAME single-r3-codex4-estimate-key COMMAND librexps-filestest single r3-codex4-estimate-key)
add_test(NAME single-r3-codex5-region-name COMMAND librexps-filestest single r3-codex5-region-name)
add_test(NAME single-r3-codex8-s-fraction COMMAND librexps-filestest single r3-codex8-s-fraction)
add_test(NAME single-r3-agy3-elements-only COMMAND librexps-filestest single r3-agy3-elements-only)
add_test(NAME single-r4-codex1-s-region COMMAND librexps-filestest single r4-codex1-s-region)
add_test(NAME single-r4-codex2-all-elements COMMAND librexps-filestest single r4-codex2-all-elements)
add_test(NAME single-r4-codex5-scan-order COMMAND librexps-filestest single r4-codex5-scan-order)
add_test(NAME single-r5-two-scans-one-band COMMAND librexps-filestest single r5-two-scans-one-band)
add_test(NAME single-r4-codex6-ascii-digits COMMAND librexps-filestest single r4-codex6-ascii-digits)
add_executable(librexps-sigmatest tests/sigma_test.cpp)   # the uncertainty of the at.%
target_link_libraries(librexps-sigmatest PRIVATE xps_core)
add_test(NAME uncertainty COMMAND librexps-sigmatest)
add_test(NAME fitting-noise COMMAND librexps-fittest noise)   # the random numbers of these tests: the same on every computer
add_test(NAME fitting-rules COMMAND librexps-fittest rules)
add_test(NAME fitting-same COMMAND librexps-fittest same)   # a given model is judged like a proposed one
add_test(NAME fitting-lacking COMMAND librexps-fittest lacking)   # a line that must lie there and is not in the model
add_test(NAME fitting-beside COMMAND librexps-fittest beside)   # lines of other elements in the scan of a line
add_test(NAME fitting-headings COMMAND librexps-fittest headings)   # what is written beside an amount
add_test(NAME fitting-cases COMMAND librexps-fittest cases)   # the size of a misfit, a doublet fitted as two peaks, the end of the scan
add_test(NAME fitting-unnamed COMMAND librexps-fittest unnamed)   # why no compound is named
add_test(NAME fitting-excluded COMMAND librexps-fittest excluded)   # the names that another line excludes
add_test(NAME fitting-part COMMAND librexps-fittest part)   # at.% of the sample or of the elements measured only
add_test(NAME fitting-deciding COMMAND librexps-fittest deciding)   # which lines would tell the compounds apart
add_test(NAME fitting-empty COMMAND librexps-fittest empty)   # a peak added where the data have none
add_test(NAME fitting-third COMMAND librexps-fittest third)   # two models, and whether the additional peak is detected
add_test(NAME fitting-derived COMMAND librexps-fittest derived)   # the misfit of one line in the uncertainty of another
add_test(NAME fitting-saved COMMAND librexps-fittest saved)   # another model chosen, saved and opened; shares and uncertainties of the table
add_test(NAME fitting-unusable COMMAND librexps-fittest unusable)   # widths and positions no peak can have: no endless loop
add_test(NAME fitting-edited COMMAND librexps-fittest edited)   # a strong line edited: the lines that take an area from it follow
add_test(NAME fitting-shaken COMMAND librexps-fittest shaken)   # what a weak line whose fit misses its data does to the others
add_test(NAME fitting-opened COMMAND librexps-fittest opened)   # proposals saved and opened again: the same numbers, texts and verdicts
add_test(NAME fitting-twice COMMAND librexps-fittest twice)   # an element measured with two lines
add_test(NAME fitting-pages COMMAND librexps-fittest pages)   # the counted line and the at.% as on Quantify
add_test(NAME fitting-readers COMMAND librexps-fittest readers)   # names, limits and satellites as the page says them
add_test(NAME fitting-noamount COMMAND librexps-fittest noamount)   # when there is no result, and what to do
add_test(NAME fitting-foreign COMMAND librexps-fittest foreign)   # lines of other elements in the table
add_test(NAME fitting-reopened COMMAND librexps-fittest reopened)   # a saved fit with two models says the same
add_test(NAME fitting-tables COMMAND librexps-fittest tables)   # splittings and factors; an older saved splitting stays
add_test(NAME fitting-stop COMMAND librexps-fittest stop)
add_test(NAME fitting-answers COMMAND librexps-fittest answers)   # the texts of three samples
add_test(NAME fitting-bent COMMAND librexps-fittest bent)   # bent backgrounds: ± and other backgrounds reach the true area
add_test(NAME fitting-sodium COMMAND librexps-fittest sodium)   # Na KLL beside O 1s
add_test(NAME fitting-elements COMMAND librexps-fittest elements)   # K 2p, Ru 3d, Ba 3d, Sb 3d, Cu 3p, Ru 3p where the scan's own line is; weak lines
add_test(NAME fitting-elsewhere COMMAND librexps-fittest elsewhere)   # the same in fits made with other programs
add_test(NAME fitting-lines COMMAND librexps-fittest lines)   # what the other lines of a sample say
add_test(NAME single-a1-4-mn-metal-proposal COMMAND librexps-fittest single a1-4-mn-metal-proposal)
add_test(NAME single-a2-4-fit-page COMMAND librexps-fittest single a2-4-fit-page)
add_test(NAME single-a2-5-uncertainty COMMAND librexps-fittest single a2-5-uncertainty)
add_test(NAME single-sf-1-fit-doublet COMMAND librexps-fittest single sf-1-fit-doublet)
add_test(NAME single-sf-4-overlap-constraint COMMAND librexps-fittest single sf-4-overlap-constraint)
add_test(NAME single-sf-5-survey COMMAND librexps-fittest single sf-5-survey)
add_test(NAME single-r2-agy1-evidence COMMAND librexps-fittest single r2-agy1-evidence)
add_test(NAME single-r2-agy3-mixed-uncertainty COMMAND librexps-fittest single r2-agy3-mixed-uncertainty)
add_test(NAME single-r2-codex4-user-first-factor COMMAND librexps-fittest single r2-codex4-user-first-factor)
add_test(NAME single-r2-codex5-fit-conversion COMMAND librexps-fittest single r2-codex5-fit-conversion)
add_test(NAME single-r3-codex6-quantify-noise COMMAND librexps-fittest single r3-codex6-quantify-noise)
add_test(NAME single-r3-codex7-background-range COMMAND librexps-fittest single r3-codex7-background-range)
add_test(NAME single-r4-codex3-background-range COMMAND librexps-fittest single r4-codex3-background-range)
add_test(NAME single-r4-codex4-background-cov COMMAND librexps-fittest single r4-codex4-background-cov)
add_test(NAME single-r4-agy2-same-background COMMAND librexps-fittest single r4-agy2-same-background)
add_test(NAME fitting-study COMMAND librexps-fittest study)   # many minutes: only with LIBREXPS_FIT_STUDY=1
set_tests_properties(fitting-study PROPERTIES SKIP_RETURN_CODE 77 TIMEOUT 7200)
if(DEFINED ENV{pythonLocation})   # CI: the interpreter actions/setup-python installed (with openpyxl)
  set(Python3_ROOT_DIR $ENV{pythonLocation})
endif()
# the first python3 on the PATH (or in the active venv), not the newest on the disk: that one often lacks openpyxl
set(Python3_FIND_STRATEGY LOCATION)
set(Python3_FIND_UNVERSIONED_NAMES FIRST)
find_package(Python3 COMPONENTS Interpreter)
if(Python3_FOUND)
  execute_process(COMMAND ${Python3_EXECUTABLE} -c "import openpyxl" RESULT_VARIABLE NO_OPENPYXL OUTPUT_QUIET ERROR_QUIET)
endif()
if(Python3_FOUND AND NOT NO_OPENPYXL)
  add_test(NAME parity COMMAND ${Python3_EXECUTABLE} -m unittest discover tests WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
  set(TEST_ENV "LIBREXPS_CLI=$<TARGET_FILE:librexps-cli>;PYTHONUTF8=1")
  if(UNIX AND NOT APPLE)   # the window's rules, offscreen
    set(WT_SOURCES ${GUI_SOURCES})
    list(FILTER WT_SOURCES EXCLUDE REGEX "gui/main.cpp$")
    add_executable(librexps-windowtest tests/window_test.cpp ${WT_SOURCES})
    target_compile_definitions(librexps-windowtest PRIVATE SPECIES_TEST="${CMAKE_CURRENT_SOURCE_DIR}/tests/species_test.json")
    target_link_libraries(librexps-windowtest PRIVATE xps_core Qt6::Network Qt6::Widgets)
    qt_add_resources(librexps-windowtest wtres PREFIX "/" BASE resources FILES resources/theme.qss resources/icon.png resources/help/problems.html
                 resources/fonts/Inter-Regular.ttf resources/fonts/Inter-Medium.ttf resources/fonts/Inter-SemiBold.ttf
                 resources/fonts/Inter-Bold.ttf resources/fonts/JetBrainsMono-Regular.ttf resources/fonts/JetBrainsMono-SemiBold.ttf)   # fonts and theme as in the program
    list(APPEND TEST_ENV "LIBREXPS_WINDOWTEST=$<TARGET_FILE:librexps-windowtest>")
    file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/fit-demo)   # mode Fit: every control, on synthetic samples
    add_test(NAME window-fit-files COMMAND librexps-fittest demo ${CMAKE_BINARY_DIR}/fit-demo)
    add_test(NAME fitting-names COMMAND librexps-fittest names ${CMAKE_BINARY_DIR}/fit-demo)   # may species be named: the checks say what the Fit page says
    add_test(NAME window-fit COMMAND librexps-windowtest fit ${CMAKE_BINARY_DIR}/fit-demo)
    add_test(NAME window-remote COMMAND librexps-windowtest remote ${CMAKE_BINARY_DIR}/fit-demo $<TARGET_FILE:librexps-cli>)   # every control has a command
    set_tests_properties(window-remote PROPERTIES FIXTURES_REQUIRED fitdemo ENVIRONMENT "QT_QPA_PLATFORM=offscreen")
    set_tests_properties(window-fit-files PROPERTIES FIXTURES_SETUP fitdemo)
    set_tests_properties(window-fit fitting-names PROPERTIES FIXTURES_REQUIRED fitdemo ENVIRONMENT "QT_QPA_PLATFORM=offscreen")
    set_tests_properties(window-fit window-remote fitting-names PROPERTIES RESOURCE_LOCK fitdemo)   # they share the demo folder: one at a time when ctest runs in parallel
  endif()
  set_tests_properties(parity PROPERTIES ENVIRONMENT "${TEST_ENV}")
else()   # never silently: a test that fails and says why
  set(NO_PARITY "The Python suite cannot run: ${Python3_EXECUTABLE} has no openpyxl. Configure with -DPython3_EXECUTABLE=/path/to/python3 that has it")
  message(WARNING "${NO_PARITY}")
  add_test(NAME parity COMMAND ${CMAKE_COMMAND} -E echo "${NO_PARITY}")
  set_tests_properties(parity PROPERTIES FAIL_REGULAR_EXPRESSION "cannot run")
endif()

include(cmake/Install.cmake)
