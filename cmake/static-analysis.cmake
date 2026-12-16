# Static analysis targets, from the cpp-analysis skill's baseline. Include it from the top-level CMakeLists.txt:
#   include(cmake/static-analysis.cmake)
# The targets run cmake/lint.py on this build directory's compile database:
#   lint           the files changed against HEAD, as the Claude Code Stop hook does
#   lint_full      every project unit; the full check before a push, on the primary preset
#   lint_release   lint_full plus clang-analyzer-* (minutes); before a release only (A14)
#   lint_cppcheck  every project unit, cppcheck alone; the other presets' part, where the code has platform branches (A12)
# The tool options live in .clang-tidy and lint.py, so CLI, IDE targets, hook and CI run the same checks.

set(CMAKE_EXPORT_COMPILE_COMMANDS ON)  # clang-tidy and cppcheck read compile_commands.json

find_package(Python3 COMPONENTS Interpreter)

# lint.py finds clang-tidy and cppcheck itself, on PATH or through CLANG_TIDY and CPPCHECK, as the hook does.
if(Python3_Interpreter_FOUND)
    set(_lint ${Python3_EXECUTABLE} ${CMAKE_CURRENT_LIST_DIR}/lint.py --build-dir ${CMAKE_BINARY_DIR})
    add_custom_target(lint COMMAND ${_lint} WORKING_DIRECTORY ${PROJECT_SOURCE_DIR} USES_TERMINAL VERBATIM)
    add_custom_target(lint_full COMMAND ${_lint} --full WORKING_DIRECTORY ${PROJECT_SOURCE_DIR} USES_TERMINAL VERBATIM)
    add_custom_target(lint_release COMMAND ${_lint} --full --analyzer
        WORKING_DIRECTORY ${PROJECT_SOURCE_DIR} USES_TERMINAL VERBATIM)
    add_custom_target(lint_cppcheck COMMAND ${_lint} --full --cppcheck-only
        WORKING_DIRECTORY ${PROJECT_SOURCE_DIR} USES_TERMINAL VERBATIM)
else()
    message(STATUS "lint targets off: needs Python 3")
endif()
