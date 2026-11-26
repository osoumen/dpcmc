//
//  main_gui.cpp
//  dpcmc-gui
//
//  GLFW + OpenGL3 + Dear ImGui によるGUI版のエントリポイント
//

#include "app.h"

#include "imgui.h"
#include "imgui_impl_glfw.h"
#include "imgui_impl_opengl3.h"
#include "implot.h"
#include "nfd.h"

#include <GLFW/glfw3.h>

#include <cstdio>
#include <fstream>
#include <string>

namespace {

App *g_app = nullptr;

void glfwErrorCallback(int error, const char *description)
{
	std::fprintf(stderr, "GLFW error %d: %s\n", error, description);
}

void dropCallback(GLFWwindow *, int count, const char **paths)
{
	if (g_app && count > 0) {
		g_app->setPendingOpen(paths[0]);
	}
}

bool fileExists(const char *path)
{
	std::ifstream ifs(path, std::ios::binary);
	return static_cast<bool>(ifs);
}

// UIフォントと、ファイル名表示用の日本語フォントを読み込む
void loadFonts(float pixelSize)
{
	ImGuiIO &io = ImGui::GetIO();
#if defined(_WIN32)
	const char *uiFonts[] = { "C:\\Windows\\Fonts\\segoeui.ttf" };
	const char *jpFonts[] = { "C:\\Windows\\Fonts\\YuGothM.ttc", "C:\\Windows\\Fonts\\meiryo.ttc", "C:\\Windows\\Fonts\\msgothic.ttc" };
#elif defined(__APPLE__)
	const char *uiFonts[] = { "/System/Library/Fonts/Supplemental/Arial.ttf", "/Library/Fonts/Arial.ttf" };
	const char *jpFonts[] = { "/System/Library/Fonts/ヒラギノ角ゴシック W3.ttc", "/System/Library/Fonts/Hiragino Sans GB.ttc" };
#else
	const char *uiFonts[] = { "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf" };
	const char *jpFonts[] = { "/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc" };
#endif
	bool loaded = false;
	for (const char *path : uiFonts) {
		if (fileExists(path) && io.Fonts->AddFontFromFileTTF(path, pixelSize)) {
			loaded = true;
			break;
		}
	}
	if (!loaded) {
		ImFontConfig config;
		config.SizePixels = pixelSize;
		io.Fonts->AddFontDefault(&config);
	}
	for (const char *path : jpFonts) {
		if (fileExists(path)) {
			ImFontConfig config;
			config.MergeMode = true;
			if (io.Fonts->AddFontFromFileTTF(path, pixelSize, &config, io.Fonts->GetGlyphRangesJapanese())) {
				break;
			}
		}
	}
}

}	// namespace

int main(int argc, char *argv[])
{
	glfwSetErrorCallback(glfwErrorCallback);
	if (!glfwInit()) {
		return 1;
	}

#if defined(__APPLE__)
	const char *glslVersion = "#version 150";
	glfwWindowHint(GLFW_CONTEXT_VERSION_MAJOR, 3);
	glfwWindowHint(GLFW_CONTEXT_VERSION_MINOR, 2);
	glfwWindowHint(GLFW_OPENGL_PROFILE, GLFW_OPENGL_CORE_PROFILE);
	glfwWindowHint(GLFW_OPENGL_FORWARD_COMPAT, GL_TRUE);
#else
	const char *glslVersion = "#version 130";
	glfwWindowHint(GLFW_CONTEXT_VERSION_MAJOR, 3);
	glfwWindowHint(GLFW_CONTEXT_VERSION_MINOR, 0);
#endif
	glfwWindowHint(GLFW_SCALE_TO_MONITOR, GLFW_TRUE);

	GLFWwindow *window = glfwCreateWindow(1280, 760, "dpcmc", nullptr, nullptr);
	if (!window) {
		glfwTerminate();
		return 1;
	}
	glfwMakeContextCurrent(window);
	glfwSwapInterval(1);

	NFD_Init();

	IMGUI_CHECKVERSION();
	ImGui::CreateContext();
	ImPlot::CreateContext();
	ImGuiIO &io = ImGui::GetIO();
	io.IniFilename = nullptr;

	ImGui::StyleColorsDark();
	ImGuiStyle &style = ImGui::GetStyle();
	style.FrameRounding = 3.0f;
	style.GrabRounding = 3.0f;

	// 高DPI対応
	// macOSではウィンドウ座標がポイント単位なので、フォントだけ高解像度で作る
	float xscale = 1.0f, yscale = 1.0f;
	glfwGetWindowContentScale(window, &xscale, &yscale);
	const float baseFontSize = 15.0f;
#if defined(__APPLE__)
	loadFonts(baseFontSize * xscale);
	io.FontGlobalScale = 1.0f / xscale;
#else
	style.ScaleAllSizes(xscale);
	loadFonts(baseFontSize * xscale);
#endif

	ImGui_ImplGlfw_InitForOpenGL(window, true);
	ImGui_ImplOpenGL3_Init(glslVersion);

	App app;
	g_app = &app;
	glfwSetDropCallback(window, dropCallback);
	if (argc > 1) {
		app.openFile(argv[1]);
	}

	std::string title;
	while (!glfwWindowShouldClose(window) && !app.wantsQuit()) {
		glfwPollEvents();
		if (glfwGetWindowAttrib(window, GLFW_ICONIFIED)) {
			glfwWaitEventsTimeout(0.1);
			continue;
		}

		ImGui_ImplOpenGL3_NewFrame();
		ImGui_ImplGlfw_NewFrame();
		ImGui::NewFrame();

		app.frame();

		ImGui::Render();
		int displayW, displayH;
		glfwGetFramebufferSize(window, &displayW, &displayH);
		glViewport(0, 0, displayW, displayH);
		glClearColor(0.1f, 0.1f, 0.1f, 1.0f);
		glClear(GL_COLOR_BUFFER_BIT);
		ImGui_ImplOpenGL3_RenderDrawData(ImGui::GetDrawData());
		glfwSwapBuffers(window);

		std::string newTitle = app.windowTitle();
		if (newTitle != title) {
			title = newTitle;
			glfwSetWindowTitle(window, title.c_str());
		}
	}

	g_app = nullptr;
	ImGui_ImplOpenGL3_Shutdown();
	ImGui_ImplGlfw_Shutdown();
	ImPlot::DestroyContext();
	ImGui::DestroyContext();
	NFD_Quit();
	glfwDestroyWindow(window);
	glfwTerminate();
	return 0;
}
