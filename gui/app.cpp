//
//  app.cpp
//  dpcmc-gui
//

#include "app.h"

#include "waveform_view.h"

#include "imgui.h"
#include "implot.h"
#include "nfd.h"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace {

const char *kDitherNames[dpcmc::kNumDitherModes] = {
	"0: Off",
	"1: Rectangle",
	"2: Triangle",
	"3: Highpassed Triangle",
};

const char *kNoiseShapeNames[dpcmc::kNoiseShapeNumModes] = {
	"0: Off",
	"1: Lowpass",
	"2: Highpass",
	"3: Equal-loudness",
};

const ImVec4 kColorInput(0.62f, 0.62f, 0.66f, 1.0f);
const ImVec4 kColorTarget(1.00f, 0.62f, 0.20f, 1.0f);
const ImVec4 kColorOutput(0.30f, 0.66f, 1.00f, 1.0f);
const ImVec4 kColorEnvelope(0.40f, 0.85f, 0.40f, 1.0f);
const ImVec4 kColorWarning(1.00f, 0.45f, 0.35f, 1.0f);

const ImVec4 kColorRange(1.00f, 0.85f, 0.30f, 1.0f);

// 0.01刻みに丸める (CLIに渡す文字列と同じ値にするため)
double roundTo100th(double v)
{
	return std::round(v * 100.0) / 100.0;
}

// 0.001秒刻みに丸める
double roundToMillisecond(double v)
{
	return std::round(v * 1000.0) / 1000.0;
}

std::string formatNumber(double v, int decimals = 2)
{
	char buf[32];
	std::snprintf(buf, sizeof(buf), "%.*f", decimals, v);
	std::string s(buf);
	while (!s.empty() && s.back() == '0') s.pop_back();
	if (!s.empty() && s.back() == '.') s.pop_back();
	return s;
}

std::string directoryOf(const std::string &path)
{
	std::string name = dpcmc::fileNameDeletingDirectory(path);
	if (name.size() >= path.size()) {
		return std::string();
	}
	return path.substr(0, path.size() - name.size());
}

bool paramsEqual(const dpcmc::Params &a, const dpcmc::Params &b)
{
	return a.gain == b.gain &&
		a.initialVolume == b.initialVolume &&
		a.centerBiasLevel == b.centerBiasLevel &&
		a.slopeWeight == b.slopeWeight &&
		a.sampleRateIndex == b.sampleRateIndex &&
		a.noResampling == b.noResampling &&
		a.ditherMode == b.ditherMode &&
		a.noiseShapeMode == b.noiseShapeMode &&
		a.linearityCorrection == b.linearityCorrection &&
		a.startSeconds == b.startSeconds &&
		a.endSeconds == b.endSeconds;
}

void helpMarker(const char *text)
{
	ImGui::SameLine();
	ImGui::TextDisabled("(?)");
	if (ImGui::BeginItemTooltip()) {
		ImGui::PushTextWrapPos(ImGui::GetFontSize() * 28.0f);
		ImGui::TextUnformatted(text);
		ImGui::PopTextWrapPos();
		ImGui::EndTooltip();
	}
}

}	// namespace

App::App()
{
	mRequestedParams = mParams;
}

App::~App()
{
	mPlayer.stop();
}

std::string App::windowTitle() const
{
	if (mInputPath.empty()) {
		return "dpcmc";
	}
	return dpcmc::fileNameDeletingDirectory(mInputPath) + " - dpcmc";
}

void App::openFile(const std::string &path)
{
	auto audio = std::make_shared<dpcmc::AudioData>();
	std::string error;
	if (!dpcmc::loadAudioFile(path, *audio, &error)) {
		mStatus = error;
		mStatusIsError = true;
		return;
	}
	if (audio->frames() == 0) {
		mStatus = "File contains no samples: " + path;
		mStatusIsError = true;
		return;
	}
	stopPlayback();
	// 範囲指定はファイルごとにリセットする
	mParams.startSeconds = 0;
	mParams.endSeconds = -1;
	mInputPath = path;
	mAudio = audio;
	++mSourceId;
	mResult.reset();
	mOutputPlayBuffer.reset();
	mInputPlayBuffer.reset();
	mCursorSeconds = 0;
	mFitRequested = true;
	mStatus.clear();
	mStatusIsError = false;
	mWorker.setSource(mAudio, mSourceId);
	mWorker.request(mParams);
	mRequestedParams = mParams;
}

bool App::resultMatchesParams() const
{
	return mResult && mResult->sourceId == mSourceId && paramsEqual(mResult->params, mParams);
}

bool App::canSave() const
{
	return resultMatchesParams() && !mResult->convert.dpcm.empty();
}

double App::fullDuration() const
{
	if (!mAudio) {
		return 0;
	}
	if (mResult && mResult->sourceId == mSourceId) {
		return mResult->fullInputDisplay.size() / mResult->convert.sampleRate;
	}
	if (mParams.noResampling) {
		return mAudio->frames() / dpcmc::sampleRateValue(mParams.sampleRateIndex);
	}
	return mAudio->frames() / mAudio->sampleRate;
}

double App::rangeEnd() const
{
	return mParams.endSeconds < 0 ? fullDuration() : mParams.endSeconds;
}

void App::setRange(double start, double end)
{
	const double full = fullDuration();
	const double minLength = 0.001;
	start = roundToMillisecond(std::max(0.0, std::min(start, full - minLength)));
	end = roundToMillisecond(std::min(end, full));
	if (end < start + minLength) {
		end = start + minLength;
	}
	mParams.startSeconds = start;
	// ファイルの最後まで選んだ場合は終了位置を指定しない
	mParams.endSeconds = (end >= full - 0.0005) ? -1 : end;
}

void App::updateResult()
{
	// パラメータが変わっていたら変換を要求する
	if (mAudio && !paramsEqual(mParams, mRequestedParams)) {
		mWorker.request(mParams);
		mRequestedParams = mParams;
	}
	std::shared_ptr<const PreviewResult> result;
	if (mWorker.poll(result) && result && result->sourceId == mSourceId) {
		mResult = result;
		rebuildPlaybackBuffers();
	}
}

void App::rebuildPlaybackBuffers()
{
	if (!mResult) {
		return;
	}
	const dpcmc::ConvertResult &conv = mResult->convert;
	if (mNesFilter) {
		mOutputPlayBuffer = std::make_shared<std::vector<float>>(applyNesOutputFilter(conv.decoded, conv.sampleRate));
		mInputPlayBuffer = std::make_shared<std::vector<float>>(applyNesOutputFilter(
			std::vector<double>(mResult->inputDisplay.begin(), mResult->inputDisplay.end()), conv.sampleRate));
	}
	else {
		// DC成分を除いて再生する
		double mean = 0;
		for (double v : conv.decoded) mean += v;
		if (!conv.decoded.empty()) mean /= conv.decoded.size();
		mOutputPlayBuffer = std::make_shared<std::vector<float>>(toFloat(conv.decoded, 1.0, mean));
		mInputPlayBuffer = std::make_shared<std::vector<float>>(toFloat(conv.input, 0.5));
	}
	if (mPlayer.isPlaying()) {
		if (mPlaySource == kPlayOutput) {
			mPlayer.replaceBuffer(mOutputPlayBuffer, conv.sampleRate);
		}
		else if (mPlaySource == kPlayInput) {
			mPlayer.replaceBuffer(mInputPlayBuffer, conv.sampleRate);
		}
	}
}

void App::startPlayback(PlaySource source)
{
	if (!mResult) {
		return;
	}
	auto buffer = (source == kPlayOutput) ? mOutputPlayBuffer : mInputPlayBuffer;
	const double rate = mResult->convert.sampleRate;
	// 再生開始位置が変換範囲外の場合は範囲の先頭から再生する
	double offset = mCursorSeconds - mResult->offsetSeconds;
	size_t start = static_cast<size_t>(std::max(0.0, offset) * rate);
	mPlayer.setLoop(mLoop);
	mPlayer.setVolume(mVolume);
	if (mPlayer.play(buffer, rate, start)) {
		mPlaySource = source;
	}
	else {
		mPlaySource = kPlayNone;
		mStatus = mPlayer.lastError();
		mStatusIsError = true;
	}
}

void App::stopPlayback()
{
	mPlayer.stop();
	mPlaySource = kPlayNone;
}

std::string App::commandLine() const
{
	const dpcmc::Params def;
	std::string cmd = "dpcmc";
	if (mParams.gain != def.gain) cmd += " -g" + formatNumber(mParams.gain);
	if (mParams.initialVolume >= 0) cmd += " -i" + std::to_string(mParams.initialVolume);
	if (mParams.centerBiasLevel != def.centerBiasLevel) cmd += " -c" + std::to_string(mParams.centerBiasLevel);
	if (mParams.slopeWeight != def.slopeWeight) cmd += " -w" + formatNumber(mParams.slopeWeight);
	if (mParams.sampleRateIndex != def.sampleRateIndex) cmd += " -r" + std::to_string(mParams.sampleRateIndex);
	if (mParams.noResampling) cmd += " -n";
	if (mParams.ditherMode != def.ditherMode) cmd += " -d" + std::to_string(mParams.ditherMode);
	if (mParams.noiseShapeMode != def.noiseShapeMode) cmd += " -s" + std::to_string(mParams.noiseShapeMode);
	if (!mParams.linearityCorrection) cmd += " -l";
	if (mParams.startSeconds > 0) cmd += " -b" + formatNumber(mParams.startSeconds, 3);
	if (mParams.endSeconds >= 0) cmd += " -t" + formatNumber(mParams.endSeconds, 3);
	std::string name = mInputPath.empty() ? std::string("input.wav") : dpcmc::fileNameDeletingDirectory(mInputPath);
	cmd += " \"" + name + "\"";
	return cmd;
}

void App::openFileDialog()
{
	nfdu8filteritem_t filters[] = {
		{ "Audio files", "wav,aif,aiff,aifc,snd,au,mat" },
	};
	nfdu8char_t *outPath = nullptr;
	std::string dir = directoryOf(mInputPath);
	nfdresult_t res = NFD_OpenDialogU8(&outPath, filters, 1, dir.empty() ? nullptr : dir.c_str());
	if (res == NFD_OKAY) {
		openFile(outPath);
		NFD_FreePathU8(outPath);
	}
	else if (res == NFD_ERROR) {
		mStatus = std::string("File dialog error: ") + NFD_GetError();
		mStatusIsError = true;
	}
}

void App::saveDmcDialog()
{
	if (!canSave() || mWorker.busy()) {
		return;
	}
	const dpcmc::ConvertResult &conv = mResult->convert;
	std::string defaultName = dpcmc::dmcFileName(dpcmc::fileNameDeletingDirectory(mInputPath), conv.initialVolume);
	std::string dir = directoryOf(mInputPath);
	nfdu8filteritem_t filters[] = {
		{ "DPCM sample", "dmc" },
	};
	nfdu8char_t *outPath = nullptr;
	nfdresult_t res = NFD_SaveDialogU8(&outPath, filters, 1,
									   dir.empty() ? nullptr : dir.c_str(), defaultName.c_str());
	if (res == NFD_OKAY) {
		std::string error;
		std::string path(outPath);
		NFD_FreePathU8(outPath);
		if (dpcmc::writeDmcFile(path, conv.dpcm, &error)) {
			mStatus = "Saved " + path + " (" + std::to_string(conv.dpcm.size()) + " bytes)";
			mStatusIsError = false;
		}
		else {
			mStatus = error;
			mStatusIsError = true;
		}
	}
	else if (res == NFD_ERROR) {
		mStatus = std::string("File dialog error: ") + NFD_GetError();
		mStatusIsError = true;
	}
}

void App::exportWavDialog()
{
	if (!canSave() || mWorker.busy() || !mOutputPlayBuffer) {
		return;
	}
	const dpcmc::ConvertResult &conv = mResult->convert;
	std::string defaultName = dpcmc::fileNameDeletingExt(dpcmc::fileNameDeletingDirectory(mInputPath)) + "_dpcm.wav";
	std::string dir = directoryOf(mInputPath);
	nfdu8filteritem_t filters[] = {
		{ "WAV audio", "wav" },
	};
	nfdu8char_t *outPath = nullptr;
	nfdresult_t res = NFD_SaveDialogU8(&outPath, filters, 1,
									   dir.empty() ? nullptr : dir.c_str(), defaultName.c_str());
	if (res == NFD_OKAY) {
		std::string path(outPath);
		NFD_FreePathU8(outPath);
		// 再生しているものと同じ波形 (NES output filter の設定を反映) を書き出す
		std::vector<double> samples(mOutputPlayBuffer->begin(), mOutputPlayBuffer->end());
		for (auto &v : samples) {
			v = std::max(-1.0, std::min(1.0, v));
		}
		std::string error;
		if (dpcmc::writeWavFile(path, samples, conv.sampleRate, &error)) {
			mStatus = "Exported " + path + (mNesFilter ? " (NES output filter applied)" : " (no filter)");
			mStatusIsError = false;
		}
		else {
			mStatus = error;
			mStatusIsError = true;
		}
	}
	else if (res == NFD_ERROR) {
		mStatus = std::string("File dialog error: ") + NFD_GetError();
		mStatusIsError = true;
	}
}

void App::frame()
{
	if (!mPendingOpen.empty()) {
		std::string path;
		path.swap(mPendingOpen);
		openFile(path);
	}
	updateResult();

	if (mPlaySource != kPlayNone && !mPlayer.isPlaying()) {
		mPlaySource = kPlayNone;
	}

	// キーボードショートカット
	ImGuiIO &io = ImGui::GetIO();
	if (!io.WantTextInput) {
		if (ImGui::IsKeyPressed(ImGuiKey_Space, false)) {
			if (mPlaySource != kPlayNone) {
				stopPlayback();
			}
			else {
				startPlayback(io.KeyShift ? kPlayInput : kPlayOutput);
			}
		}
	}
	if (io.KeyCtrl || io.KeySuper) {
		if (ImGui::IsKeyPressed(ImGuiKey_O, false)) openFileDialog();
		if (ImGui::IsKeyPressed(ImGuiKey_S, false)) saveDmcDialog();
		if (ImGui::IsKeyPressed(ImGuiKey_E, false)) exportWavDialog();
	}

	const ImGuiViewport *viewport = ImGui::GetMainViewport();
	ImGui::SetNextWindowPos(viewport->WorkPos);
	ImGui::SetNextWindowSize(viewport->WorkSize);
	ImGuiWindowFlags flags = ImGuiWindowFlags_NoDecoration | ImGuiWindowFlags_NoMove |
		ImGuiWindowFlags_NoSavedSettings | ImGuiWindowFlags_MenuBar | ImGuiWindowFlags_NoBringToFrontOnFocus;
	ImGui::PushStyleVar(ImGuiStyleVar_WindowRounding, 0.0f);
	ImGui::PushStyleVar(ImGuiStyleVar_WindowBorderSize, 0.0f);
	ImGui::Begin("dpcmc", nullptr, flags);
	ImGui::PopStyleVar(2);

	drawMenuBar();

	const float panelWidth = ImGui::GetFontSize() * 24.0f;
	ImGui::BeginChild("##params", ImVec2(panelWidth, 0), ImGuiChildFlags_Borders);
	drawParameterPanel();
	ImGui::EndChild();

	ImGui::SameLine();

	ImGui::BeginChild("##main", ImVec2(0, 0));
	drawTransport();
	drawWaveform();
	ImGui::EndChild();

	ImGui::End();
}

void App::drawMenuBar()
{
	if (!ImGui::BeginMenuBar()) {
		return;
	}
#ifdef __APPLE__
	const char *openShortcut = "Cmd+O";
	const char *saveShortcut = "Cmd+S";
	const char *exportShortcut = "Cmd+E";
#else
	const char *openShortcut = "Ctrl+O";
	const char *saveShortcut = "Ctrl+S";
	const char *exportShortcut = "Ctrl+E";
#endif
	if (ImGui::BeginMenu("File")) {
		if (ImGui::MenuItem("Open...", openShortcut)) {
			openFileDialog();
		}
		if (ImGui::MenuItem("Save .dmc...", saveShortcut, false, canSave())) {
			saveDmcDialog();
		}
		if (ImGui::MenuItem("Export output .wav...", exportShortcut, false, canSave())) {
			exportWavDialog();
		}
		ImGui::Separator();
		if (ImGui::MenuItem("Quit")) {
			mQuit = true;
		}
		ImGui::EndMenu();
	}
	ImGui::EndMenuBar();
}

void App::drawParameterPanel()
{
	// 入力ファイル
	ImGui::SeparatorText("Input");
	if (ImGui::Button("Open...")) {
		openFileDialog();
	}
	ImGui::SameLine();
	ImGui::BeginDisabled(!canSave());
	if (ImGui::Button("Save .dmc...")) {
		saveDmcDialog();
	}
	ImGui::SameLine();
	if (ImGui::Button("Export .wav...")) {
		exportWavDialog();
	}
	ImGui::SetItemTooltip("Save the converted sound as a WAV file.\nThe NES output filter is applied when it is turned on.");
	ImGui::EndDisabled();

	if (mAudio) {
		ImGui::TextWrapped("%s", dpcmc::fileNameDeletingDirectory(mInputPath).c_str());
		ImGui::TextDisabled("%.0f Hz, %u ch, %.3f s", mAudio->sampleRate, mAudio->channels,
							mAudio->frames() / mAudio->sampleRate);
	}
	else {
		ImGui::TextDisabled("Drop a WAV / AIFF file here.");
	}

	// 変換範囲
	ImGui::SeparatorText("Range");
	ImGui::BeginDisabled(!mAudio);
	ImGui::PushItemWidth(-ImGui::GetFontSize() * 7.5f);
	double start = mParams.startSeconds;
	double end = rangeEnd();
	if (ImGui::InputDouble("Start (-b)", &start, 0.01, 0.1, "%.3f s")) {
		setRange(start, end);
	}
	if (ImGui::InputDouble("End (-t)", &end, 0.01, 0.1, "%.3f s")) {
		setRange(mParams.startSeconds, end);
	}
	ImGui::PopItemWidth();
	if (ImGui::SmallButton("Start at cursor")) {
		setRange(mCursorSeconds, rangeEnd());
	}
	ImGui::SameLine();
	if (ImGui::SmallButton("End at cursor")) {
		setRange(mParams.startSeconds, mCursorSeconds);
	}
	ImGui::SameLine();
	if (ImGui::SmallButton("Whole file")) {
		mParams.startSeconds = 0;
		mParams.endSeconds = -1;
	}
	ImGui::TextDisabled("Length %.3f s. Drag the yellow lines to change.", rangeEnd() - mParams.startSeconds);
	ImGui::EndDisabled();

	// パラメータ
	ImGui::SeparatorText("Parameters");
	ImGui::PushItemWidth(-ImGui::GetFontSize() * 7.5f);

	float gain = static_cast<float>(mParams.gain);
	if (ImGui::SliderFloat("Gain (-g)", &gain, 0.1f, 8.0f, "%.2f", ImGuiSliderFlags_Logarithmic)) {
		mParams.gain = std::max(0.01, roundTo100th(gain));
	}
	helpMarker("Input volume multiplier.\nRaise it when the converted waveform is small; lower it when it clips.");

	if (ImGui::Checkbox("Auto##iv", &mAutoInitialVolume)) {
		mParams.initialVolume = mAutoInitialVolume ? -1 : mManualInitialVolume;
	}
	ImGui::SameLine();
	ImGui::BeginDisabled(mAutoInitialVolume);
	int iv = mAutoInitialVolume && mResult ? mResult->convert.initialVolume : mManualInitialVolume;
	if (ImGui::SliderInt("Initial (-i)", &iv, 0, 126)) {
		mManualInitialVolume = iv & ~1;
		mParams.initialVolume = mManualInitialVolume;
	}
	ImGui::EndDisabled();
	helpMarker("Initial DPCM level ($4011) the waveform starts from.\nOnly even values are used.");

	ImGui::SliderInt("Center (-c)", &mParams.centerBiasLevel, 0, 127);
	helpMarker("Level the waveform center follows automatically.\n"
			   "0 sticks to the bottom, 127 to the top, 64 stays close to the original.\n"
			   "Higher centers are less noisy with linearity correction, but respond more slowly.");

	float weight = static_cast<float>(mParams.slopeWeight);
	if (ImGui::SliderFloat("Weight (-w)", &weight, 0.0f, 4.0f, "%.2f")) {
		mParams.slopeWeight = roundTo100th(weight);
	}
	helpMarker("Weight of the center-correction curve from the detected envelope.\n"
			   "Lower it if the output drifts from the center; raise it if the output sticks to the top or bottom.");

	char rateLabel[64];
	std::snprintf(rateLabel, sizeof(rateLabel), "%2d: %.1f Hz", mParams.sampleRateIndex,
				  dpcmc::sampleRateValue(mParams.sampleRateIndex));
	if (ImGui::BeginCombo("Rate (-r)", rateLabel)) {
		for (int i=0; i<dpcmc::kNumSampleRates; ++i) {
			char label[64];
			std::snprintf(label, sizeof(label), "%2d: %.1f Hz", i, dpcmc::sampleRateValue(i));
			if (ImGui::Selectable(label, i == mParams.sampleRateIndex)) {
				mParams.sampleRateIndex = i;
			}
		}
		ImGui::EndCombo();
	}
	helpMarker("Output sample rate (NTSC). Choose the rate the sample will be played at;\nit also affects envelope detection.");

	ImGui::Checkbox("No resampling (-n)", &mParams.noResampling);
	helpMarker("Treat the input as if it already had the output sample rate.");

	ImGui::Combo("Dither (-d)", &mParams.ditherMode, kDitherNames, dpcmc::kNumDitherModes);
	helpMarker("Dither noise added before quantization.\nRecommended together with noise shaping.");

	ImGui::Combo("Noise shape (-s)", &mParams.noiseShapeMode, kNoiseShapeNames, dpcmc::kNoiseShapeNumModes);
	helpMarker("Moves quantization noise to a less audible band.\n"
			   "Equal-loudness reduces noise around 4 kHz and is usually the most effective.");

	ImGui::Checkbox("Linearity correction", &mParams.linearityCorrection);
	helpMarker("Compensate the non-linear DAC of the NES. Turning it off is the same as -l.");

	ImGui::PopItemWidth();

	if (ImGui::Button("Reset to defaults")) {
		// 範囲指定はそのままにする
		double start = mParams.startSeconds, end = mParams.endSeconds;
		mParams = dpcmc::Params();
		mParams.startSeconds = start;
		mParams.endSeconds = end;
		mAutoInitialVolume = true;
	}

	drawInfoPanel();

	// CLI版で同じ結果を得るためのコマンドライン
	ImGui::SeparatorText("Command line");
	std::string cmd = commandLine();
	ImGui::PushTextWrapPos(0.0f);
	ImGui::TextDisabled("%s", cmd.c_str());
	ImGui::PopTextWrapPos();
	if (ImGui::SmallButton("Copy")) {
		ImGui::SetClipboardText(cmd.c_str());
	}

	if (!mStatus.empty()) {
		ImGui::Separator();
		ImGui::PushTextWrapPos(0.0f);
		if (mStatusIsError) {
			ImGui::TextColored(kColorWarning, "%s", mStatus.c_str());
		}
		else {
			ImGui::TextUnformatted(mStatus.c_str());
		}
		ImGui::PopTextWrapPos();
	}
}

void App::drawInfoPanel()
{
	ImGui::SeparatorText("Result");
	if (!mResult) {
		ImGui::TextDisabled(mAudio ? "Converting..." : "No input.");
		return;
	}
	const dpcmc::ConvertResult &conv = mResult->convert;
	const int bytes = static_cast<int>(conv.dpcm.size());
	if (conv.srcFrames == 0) {
		ImGui::TextColored(kColorWarning, "The range is empty.");
		return;
	}

	if (ImGui::BeginTable("##info", 2, ImGuiTableFlags_SizingStretchProp)) {
		auto row = [](const char *name) {
			ImGui::TableNextRow();
			ImGui::TableSetColumnIndex(0);
			ImGui::TextDisabled("%s", name);
			ImGui::TableSetColumnIndex(1);
		};
		row("Size");
		if (bytes > dpcmc::kMaxDpcmBytes) {
			ImGui::TextColored(kColorWarning, "%d bytes (max %d)", bytes, dpcmc::kMaxDpcmBytes);
		}
		else {
			ImGui::Text("%d bytes", bytes);
		}
		row("Samples");
		ImGui::Text("%d + %d padding", conv.srcFrames, conv.dpcmFrames - conv.srcFrames);
		row("Length");
		ImGui::Text("%.3f s @ %.1f Hz", conv.dpcmFrames / conv.sampleRate, conv.sampleRate);
		row("Initial volume");
		ImGui::Text("%d", conv.initialVolume);
		row("Max volume");
		if (conv.maxVolume >= 126) {
			ImGui::TextColored(kColorWarning, "%d (clipping)", conv.maxVolume);
		}
		else {
			ImGui::Text("%d", conv.maxVolume);
		}
		row("Registers");
		if (bytes > 0 && bytes <= dpcmc::kMaxDpcmBytes) {
			ImGui::Text("$4010=$%02X $4011=$%02X $4013=$%02X",
						mResult->params.sampleRateIndex, conv.initialVolume, (bytes - 1) / 16);
		}
		else {
			ImGui::Text("$4010=$%02X $4011=$%02X", mResult->params.sampleRateIndex, conv.initialVolume);
		}
		ImGui::EndTable();
	}
	if (!resultMatchesParams() || mWorker.busy()) {
		ImGui::TextDisabled("Converting...");
	}
	else {
		ImGui::TextDisabled("Converted in %.0f ms", mResult->computeSeconds * 1000.0);
	}
}

void App::drawTransport()
{
	const bool canPlay = mResult != nullptr;
	ImGui::BeginDisabled(!canPlay);
	bool playingOutput = mPlaySource == kPlayOutput;
	bool playingInput = mPlaySource == kPlayInput;
	if (ImGui::Button(playingOutput ? "Stop##out" : "Play output")) {
		if (playingOutput) stopPlayback(); else startPlayback(kPlayOutput);
	}
	ImGui::SetItemTooltip("Space");
	ImGui::SameLine();
	if (ImGui::Button(playingInput ? "Stop##in" : "Play input")) {
		if (playingInput) stopPlayback(); else startPlayback(kPlayInput);
	}
	ImGui::SetItemTooltip("Shift+Space");
	ImGui::EndDisabled();

	ImGui::SameLine();
	if (ImGui::Checkbox("Loop", &mLoop)) {
		mPlayer.setLoop(mLoop);
	}
	ImGui::SameLine();
	if (ImGui::Checkbox("NES output filter", &mNesFilter)) {
		rebuildPlaybackBuffers();
	}
	ImGui::SetItemTooltip("Apply the NES output filters (90 Hz / 440 Hz high-pass, 14 kHz low-pass) during playback.");
	ImGui::SameLine();
	ImGui::SetNextItemWidth(ImGui::GetFontSize() * 7.0f);
	if (ImGui::SliderFloat("Volume", &mVolume, 0.0f, 1.0f, "%.2f")) {
		mPlayer.setVolume(mVolume);
	}

	// 表示する波形
	ImGui::TextDisabled("Show:");
	ImGui::SameLine();
	ImGui::PushStyleColor(ImGuiCol_CheckMark, kColorInput);
	ImGui::Checkbox("Input", &mShowInput);
	ImGui::PopStyleColor();
	ImGui::SetItemTooltip("Input waveform after sample rate conversion, placed around the center level.");
	ImGui::SameLine();
	ImGui::PushStyleColor(ImGuiCol_CheckMark, kColorTarget);
	ImGui::Checkbox("Center-corrected", &mShowTarget);
	ImGui::PopStyleColor();
	ImGui::SetItemTooltip("Target waveform after center tracking and linearity correction (same as -p).");
	ImGui::SameLine();
	ImGui::PushStyleColor(ImGuiCol_CheckMark, kColorOutput);
	ImGui::Checkbox("Output", &mShowOutput);
	ImGui::PopStyleColor();
	ImGui::SetItemTooltip("Decoded DPCM output with the NES DAC curve (same as -o).");
	ImGui::SameLine();
	ImGui::PushStyleColor(ImGuiCol_CheckMark, kColorEnvelope);
	ImGui::Checkbox("Envelope", &mShowEnvelope);
	ImGui::PopStyleColor();
	ImGui::SetItemTooltip("Detected envelope used for center tracking (same as -e).");
	ImGui::SameLine();
	if (ImGui::Button("Fit")) {
		mFitRequested = true;
	}
	ImGui::SameLine();
	ImGui::TextDisabled("Drag: pan  Wheel: zoom  Click: set play position");
}

void App::drawWaveform()
{
	const double rate = mResult ? mResult->convert.sampleRate : 1.0;
	const double offset = mResult ? mResult->offsetSeconds : 0.0;
	// 横軸は入力ファイル全体の時間。変換結果は変換範囲の開始位置から表示する
	double duration = std::max(fullDuration(), 1e-3);
	if (mResult) {
		duration = std::max(duration, offset + mResult->convert.dpcmFrames / rate);
	}
	if (!mAudio) {
		duration = 1.0;
	}

	if (!ImPlot::BeginPlot("##waveform", ImVec2(-1, -1), ImPlotFlags_NoMenus | ImPlotFlags_NoBoxSelect)) {
		return;
	}
	ImPlot::SetupAxes("Time (s)", "DAC output", 0, 0);
	ImPlot::SetupAxisLimits(ImAxis_X1, 0, duration, mFitRequested ? ImPlotCond_Always : ImPlotCond_Once);
	ImPlot::SetupAxisLimits(ImAxis_Y1, -0.05, 1.05, mFitRequested ? ImPlotCond_Always : ImPlotCond_Once);
	ImPlot::SetupAxisLimitsConstraints(ImAxis_X1, -0.05 * duration, duration * 1.05);
	ImPlot::SetupAxisLimitsConstraints(ImAxis_Y1, -0.5, 1.5);
	ImPlot::SetupLegend(ImPlotLocation_NorthEast);
	ImPlot::SetupFinish();
	mFitRequested = false;

	const ImPlotRect limits = ImPlot::GetPlotLimits();
	const float width = ImPlot::GetPlotSize().x;

	if (mResult) {
		const dpcmc::ConvertResult &conv = mResult->convert;

		// DPCM値の上限・下限と中心値
		double rails[2] = { dpcmc::linearToDacCurve(0.0), dpcmc::linearToDacCurve(126.0) };
		ImPlot::SetNextLineStyle(ImVec4(1, 1, 1, 0.25f));
		ImPlot::PlotInfLines("##rails", rails, 2, ImPlotInfLinesFlags_Horizontal);
		double center = dpcmc::linearToDacCurve(mResult->params.centerBiasLevel);
		ImPlot::SetNextLineStyle(ImVec4(1, 1, 1, 0.25f));
		ImPlot::PlotInfLines("##center", &center, 1, ImPlotInfLinesFlags_Horizontal);
		ImPlot::TagY(center, ImVec4(0.4f, 0.4f, 0.4f, 1), "c%d", mResult->params.centerBiasLevel);

		if (mShowInput) {
			ImPlot::SetNextLineStyle(kColorInput);
			plotWaveform("Input", mResult->fullInputDisplay, rate, limits.X.Min, limits.X.Max, width, false);
		}
		if (mShowEnvelope) {
			ImPlot::SetNextLineStyle(kColorEnvelope);
			plotWaveform("Envelope", conv.envelope, rate, limits.X.Min, limits.X.Max, width, false, offset);
		}
		if (mShowTarget) {
			ImPlot::SetNextLineStyle(kColorTarget);
			plotWaveform("Center-corrected", mResult->targetDisplay, rate, limits.X.Min, limits.X.Max, width, false, offset);
		}
		if (mShowOutput) {
			ImPlot::SetNextLineStyle(kColorOutput);
			plotWaveform("Output", mResult->outputDisplay, rate, limits.X.Min, limits.X.Max, width, true, offset);
		}

		// パディング部分
		if (conv.dpcmFrames > conv.srcFrames) {
			double padStart = offset + conv.srcFrames / rate;
			ImPlot::SetNextLineStyle(ImVec4(1, 1, 1, 0.15f));
			ImPlot::PlotInfLines("##pad", &padStart, 1);
		}
	}

	if (mAudio) {
		// 変換範囲外を暗くする
		double start = mParams.startSeconds;
		double end = rangeEnd();
		ImPlot::PushPlotClipRect();
		ImDrawList *drawList = ImPlot::GetPlotDrawList();
		const ImU32 shade = IM_COL32(0, 0, 0, 140);
		if (start > limits.X.Min) {
			drawList->AddRectFilled(ImPlot::PlotToPixels(limits.X.Min, limits.Y.Max),
									ImPlot::PlotToPixels(start, limits.Y.Min), shade);
		}
		if (end < limits.X.Max) {
			drawList->AddRectFilled(ImPlot::PlotToPixels(end, limits.Y.Max),
									ImPlot::PlotToPixels(limits.X.Max, limits.Y.Min), shade);
		}
		ImPlot::PopPlotClipRect();

		// 開始・終了位置のドラッグ
		bool startDragged = ImPlot::DragLineX(1, &start, kColorRange, 2.0f);
		bool endDragged = ImPlot::DragLineX(2, &end, kColorRange, 2.0f);
		ImPlot::TagX(start, kColorRange, "Start");
		ImPlot::TagX(end, kColorRange, "End");
		if (startDragged) {
			setRange(start, rangeEnd());
		}
		else if (endDragged) {
			setRange(mParams.startSeconds, end);
		}
	}

	if (mResult) {
		// 再生開始位置と再生位置
		double cursor = mCursorSeconds;
		ImPlot::SetNextLineStyle(ImVec4(1.0f, 1.0f, 1.0f, 0.5f));
		ImPlot::PlotInfLines("##cursor", &cursor, 1);
		if (mPlayer.isPlaying() && mPlayer.sampleRate() > 0) {
			double playhead = offset + mPlayer.position() / mPlayer.sampleRate();
			ImPlot::SetNextLineStyle(ImVec4(1.0f, 1.0f, 1.0f, 0.9f), 1.5f);
			ImPlot::PlotInfLines("##playhead", &playhead, 1);
		}

		// クリック(ドラッグなし)で再生開始位置を設定
		if (ImPlot::IsPlotHovered() && ImGui::IsMouseReleased(ImGuiMouseButton_Left) &&
			ImGui::GetIO().MouseDragMaxDistanceSqr[ImGuiMouseButton_Left] < 9.0f) {
			mCursorSeconds = std::max(0.0, std::min(ImPlot::GetPlotMousePos().x, duration));
		}
	}
	else if (!mAudio) {
		ImPlot::PlotText("Open or drop a WAV / AIFF file", 0.5 * duration, 0.5);
	}
	ImPlot::EndPlot();
}
