# GUI版 dpcmc (dpcmc-gui)
# 依存ライブラリは configure 時に FetchContent で取得する

include(FetchContent)

set(GLFW_BUILD_DOCS OFF CACHE BOOL "" FORCE)
set(GLFW_BUILD_TESTS OFF CACHE BOOL "" FORCE)
set(GLFW_BUILD_EXAMPLES OFF CACHE BOOL "" FORCE)
set(GLFW_INSTALL OFF CACHE BOOL "" FORCE)
set(NFD_INSTALL OFF CACHE BOOL "" FORCE)
set(NFD_BUILD_TESTS OFF CACHE BOOL "" FORCE)

FetchContent_Declare(glfw
    URL https://github.com/glfw/glfw/archive/refs/tags/3.4.tar.gz
    URL_HASH SHA256=c038d34200234d071fae9345bc455e4a8f2f544ab60150765d7704e08f3dac01
    DOWNLOAD_EXTRACT_TIMESTAMP TRUE)
FetchContent_Declare(imgui
    URL https://github.com/ocornut/imgui/archive/refs/tags/v1.91.9.tar.gz
    URL_HASH SHA256=3872a5f90df78fced023c1945f4466b654fd74573370b77b17742149763a7a7c
    DOWNLOAD_EXTRACT_TIMESTAMP TRUE)
FetchContent_Declare(implot
    URL https://github.com/epezent/implot/archive/refs/tags/v0.16.tar.gz
    URL_HASH SHA256=961df327d8a756304d1b0a67316eebdb1111d13d559f0d3415114ec0eb30abd1
    DOWNLOAD_EXTRACT_TIMESTAMP TRUE)
FetchContent_Declare(nfd
    URL https://github.com/btzy/nativefiledialog-extended/archive/refs/tags/v1.2.1.tar.gz
    URL_HASH SHA256=443697a857c4efacbe08cdaf5182724fa9d9b9a79b8feff2a1601bde1df46b07
    DOWNLOAD_EXTRACT_TIMESTAMP TRUE)

FetchContent_MakeAvailable(glfw imgui implot nfd)

# miniaudio はシングルヘッダなのでヘッダファイルのみ取得する
set(MINIAUDIO_DIR ${CMAKE_CURRENT_BINARY_DIR}/miniaudio)
if (NOT EXISTS ${MINIAUDIO_DIR}/miniaudio.h)
    file(DOWNLOAD
        https://raw.githubusercontent.com/mackron/miniaudio/0.11.22/miniaudio.h
        ${MINIAUDIO_DIR}/miniaudio.h
        EXPECTED_HASH SHA256=9019743287e443c55e5737a7297f38e5e358561701d6db2d905afb114390c410
        STATUS MINIAUDIO_STATUS)
    list(GET MINIAUDIO_STATUS 0 MINIAUDIO_STATUS_CODE)
    if (NOT MINIAUDIO_STATUS_CODE EQUAL 0)
        file(REMOVE ${MINIAUDIO_DIR}/miniaudio.h)
        message(FATAL_ERROR "Failed to download miniaudio.h: ${MINIAUDIO_STATUS}")
    endif ()
endif ()

find_package(OpenGL REQUIRED)

add_library(dpcmc_imgui STATIC
    ${imgui_SOURCE_DIR}/imgui.cpp
    ${imgui_SOURCE_DIR}/imgui_draw.cpp
    ${imgui_SOURCE_DIR}/imgui_tables.cpp
    ${imgui_SOURCE_DIR}/imgui_widgets.cpp
    ${imgui_SOURCE_DIR}/imgui_demo.cpp
    ${imgui_SOURCE_DIR}/backends/imgui_impl_glfw.cpp
    ${imgui_SOURCE_DIR}/backends/imgui_impl_opengl3.cpp
    ${implot_SOURCE_DIR}/implot.cpp
    ${implot_SOURCE_DIR}/implot_items.cpp
)
target_include_directories(dpcmc_imgui PUBLIC
    ${imgui_SOURCE_DIR}
    ${imgui_SOURCE_DIR}/backends
    ${implot_SOURCE_DIR})
target_link_libraries(dpcmc_imgui PUBLIC glfw OpenGL::GL)

set(DPCMC_GUI_SOURCES
    main_gui.cpp
    app.cpp
    app.h
    audio_player.cpp
    audio_player.h
    conversion_worker.cpp
    conversion_worker.h
    waveform_view.cpp
    waveform_view.h
)

if (WIN32)
    list(APPEND DPCMC_GUI_SOURCES dpcmc-gui.manifest)
endif ()

add_executable(dpcmc-gui WIN32 MACOSX_BUNDLE ${DPCMC_GUI_SOURCES})
target_compile_features(dpcmc-gui PRIVATE cxx_std_14)
target_include_directories(dpcmc-gui PRIVATE ${MINIAUDIO_DIR})
target_link_libraries(dpcmc-gui PRIVATE dpcmc_core dpcmc_imgui nfd)

find_package(Threads REQUIRED)
target_link_libraries(dpcmc-gui PRIVATE Threads::Threads)

if (APPLE)
    target_compile_definitions(dpcmc-gui PRIVATE GL_SILENCE_DEPRECATION)
    target_link_libraries(dpcmc-gui PRIVATE
        "-framework CoreFoundation" "-framework CoreAudio" "-framework AudioToolbox")
    set_target_properties(dpcmc-gui PROPERTIES
        OUTPUT_NAME "dpcmc-gui"
        MACOSX_BUNDLE_BUNDLE_NAME "dpcmc"
        MACOSX_BUNDLE_GUI_IDENTIFIER "com.osoumen.dpcmc"
        MACOSX_BUNDLE_SHORT_VERSION_STRING "1.0"
        MACOSX_BUNDLE_BUNDLE_VERSION "1.0")
elseif (UNIX)
    target_link_libraries(dpcmc-gui PRIVATE ${CMAKE_DL_LIBS} m)
endif ()

if (MSVC)
    # WIN32 サブシステムでも main() をエントリポイントにする
    target_link_options(dpcmc-gui PRIVATE "/ENTRY:mainCRTStartup")
    target_compile_options(dpcmc-gui PRIVATE /utf-8)
endif ()
