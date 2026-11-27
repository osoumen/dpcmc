//
//  app.h
//  dpcmc-gui
//

#pragma once

#include "audio_player.h"
#include "conversion_worker.h"
#include "dpcm_core.h"

#include <memory>
#include <string>
#include <vector>

class App {
public:
	App();
	~App();

	// 毎フレーム呼ぶ。ウィンドウ全体にUIを描画する
	void frame();

	void openFile(const std::string &path);
	// ファイルのドロップなど、描画処理の外から受け取ったパス
	void setPendingOpen(const std::string &path) { mPendingOpen = path; }

	bool wantsQuit() const { return mQuit; }
	std::string windowTitle() const;

private:
	enum PlaySource {
		kPlayNone,
		kPlayOutput,
		kPlayInput,
	};

	void drawMenuBar();
	void drawParameterPanel();
	void drawInfoPanel();
	void drawTransport();
	void drawWaveform();

	void openFileDialog();
	void saveDmcDialog();
	void exportWavDialog();
	bool canSave() const;

	// 範囲指定
	double fullDuration() const;
	double rangeEnd() const;
	void setRange(double start, double end);

	void updateResult();
	void rebuildPlaybackBuffers();
	void startPlayback(PlaySource source);
	void stopPlayback();
	bool resultMatchesParams() const;

	std::string commandLine() const;

	ConversionWorker	mWorker;
	AudioPlayer			mPlayer;

	std::string			mInputPath;
	std::shared_ptr<const dpcmc::AudioData> mAudio;
	uint64_t			mSourceId = 0;
	std::string			mStatus;
	bool				mStatusIsError = false;
	std::string			mPendingOpen;

	dpcmc::Params		mParams;
	dpcmc::Params		mRequestedParams;
	bool				mAutoInitialVolume = true;
	int					mManualInitialVolume = 64;
	bool				mRequestPending = false;

	std::shared_ptr<const PreviewResult> mResult;

	// 再生
	PlaySource			mPlaySource = kPlayNone;
	bool				mLoop = false;
	bool				mNesFilter = true;
	float				mVolume = 0.8f;
	std::shared_ptr<const std::vector<float>> mOutputPlayBuffer;
	std::shared_ptr<const std::vector<float>> mInputPlayBuffer;

	// 表示
	bool				mShowInput = true;
	bool				mShowTarget = false;
	bool				mShowOutput = true;
	bool				mShowEnvelope = false;
	double				mCursorSeconds = 0;
	bool				mFitRequested = false;

	bool				mQuit = false;
};
