cmake_minimum_required(VERSION 3.15)
project(NuclearCore LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# ── Dependencies (local copies in deps/) ─────────────────────────────────────

# GLFW — windowing / OpenGL context
set(GLFW_BUILD_EXAMPLES OFF CACHE BOOL "" FORCE)
set(GLFW_BUILD_TESTS    OFF CACHE BOOL "" FORCE)
set(GLFW_BUILD_DOCS     OFF CACHE BOOL "" FORCE)
set(GLFW_INSTALL        OFF CACHE BOOL "" FORCE)
add_subdirectory(deps/glfw)

# Dear ImGui — immediate-mode GUI (no CMakeLists.txt, manual target)
set(IMGUI_DIR ${CMAKE_CURRENT_SOURCE_DIR}/deps/imgui)
add_library(imgui_lib STATIC
    ${IMGUI_DIR}/imgui.cpp
    ${IMGUI_DIR}/imgui_demo.cpp
    ${IMGUI_DIR}/imgui_draw.cpp
    ${IMGUI_DIR}/imgui_tables.cpp
    ${IMGUI_DIR}/imgui_widgets.cpp
    ${IMGUI_DIR}/backends/imgui_impl_glfw.cpp
    ${IMGUI_DIR}/backends/imgui_impl_opengl3.cpp
)
target_include_directories(imgui_lib PUBLIC
    ${IMGUI_DIR}
    ${IMGUI_DIR}/backends
)
target_link_libraries(imgui_lib PUBLIC glfw)

# ImPlot — 2D plotting companion for ImGui
set(IMPLOT_DIR ${CMAKE_CURRENT_SOURCE_DIR}/deps/implot)
add_library(implot_lib STATIC
    ${IMPLOT_DIR}/implot.cpp
    ${IMPLOT_DIR}/implot_items.cpp
)
target_include_directories(implot_lib PUBLIC ${IMPLOT_DIR})
target_link_libraries(implot_lib PUBLIC imgui_lib)

# ── Find OpenGL ──────────────────────────────────────────────────────────────
find_package(OpenGL REQUIRED)

# ── Physics library (no GUI dependencies) ────────────────────────────────────
set(NUCLEAR_LIB_SOURCES
    ${CMAKE_CURRENT_SOURCE_DIR}/NuclearSystem.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/NumericalSolverNuc.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/nuclear_c_api.cpp
)

set(NUCLEAR_LIB_HEADERS
    ${CMAKE_CURRENT_SOURCE_DIR}/NuclearSystem.h
    ${CMAKE_CURRENT_SOURCE_DIR}/NumericalSolverNuc.h
    ${CMAKE_CURRENT_SOURCE_DIR}/NuclearConstants.h
    ${CMAKE_CURRENT_SOURCE_DIR}/NuclearExport.h
    ${CMAKE_CURRENT_SOURCE_DIR}/nuclear_c_api.h
)

add_library(NuclearPhysics STATIC ${NUCLEAR_LIB_SOURCES} ${NUCLEAR_LIB_HEADERS})
target_include_directories(NuclearPhysics PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})

if(MSVC)
    target_compile_definitions(NuclearPhysics PUBLIC _USE_MATH_DEFINES NOMINMAX)
    target_compile_options(NuclearPhysics PRIVATE /W3)
else()
    target_compile_options(NuclearPhysics PRIVATE -Wall -Wextra -pedantic)
endif()

set_target_properties(NuclearPhysics PROPERTIES
    CXX_STANDARD 17
    CXX_STANDARD_REQUIRED ON
)

# ── Source files (GUI application) ───────────────────────────────────────────
set(SOURCES
    ${CMAKE_CURRENT_SOURCE_DIR}/main.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/GuiApp.cpp
)

set(HEADERS
    ${CMAKE_CURRENT_SOURCE_DIR}/GuiApp.h
)

# ── Executable ───────────────────────────────────────────────────────────────
add_executable(NuclearCore ${SOURCES} ${HEADERS})

# ── Include / link ───────────────────────────────────────────────────────────
target_include_directories(NuclearCore PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(NuclearCore PRIVATE NuclearPhysics imgui_lib implot_lib OpenGL::GL)

# ── Platform-specific settings (GUI executable) ─────────────────────────────
if(MSVC)
    target_precompile_headers(NuclearCore PRIVATE pch.h)
    target_compile_options(NuclearCore PRIVATE /W3)
else()
    target_compile_options(NuclearCore PRIVATE -Wall -Wextra -pedantic)
endif()
