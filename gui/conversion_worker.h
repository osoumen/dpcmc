//
//  conversion_worker.h
//  dpcmc-gui
//
//  パラメータ変更のたびにバックグラウンドでDPCM変換を行う
//

#pragma once

#include "dpcm_core.h"

#include <condition_variable>
#include <cstdint>
#include <memory>
#include <mutex>
#include <thread>

struct PreviewResult {
	uint64_t			sourceId = 0;
	dpcmc::Params		params;
	dpcmc::ConvertResult convert;
	// 変換範囲の開始位置 (秒)。変換結果の波形はこの位置から表示する
	double				offsetSeconds = 0;
	// 表示用にDAC出力値(0..1)へ変換した波形
	std::vector<double>	fullInputDisplay;	// 範囲指定前の入力波形全体 (中心値を基準に配置)
	std::vector<double>	inputDisplay;		// 変換範囲の入力波形
	std::vector<double>	targetDisplay;		// 中心位置補正後の目標波形
	std::vector<double>	outputDisplay;		// 変換後の波形
	double				computeSeconds = 0;
};

class ConversionWorker {
public:
	ConversionWorker();
	~ConversionWorker();

	// 入力波形を差し替える。以前の結果は破棄される
	void setSource(std::shared_ptr<const dpcmc::AudioData> audio, uint64_t sourceId);
	// 変換を要求する (最新の要求のみ処理される)
	void request(const dpcmc::Params &params);
	// 新しい結果があれば out に入れて true を返す
	bool poll(std::shared_ptr<const PreviewResult> &out);
	bool busy() const;

private:
	void run();

	mutable std::mutex		mMutex;
	std::condition_variable	mCond;
	std::thread				mThread;
	bool					mQuit = false;
	bool					mHasRequest = false;
	bool					mBusy = false;
	dpcmc::Params			mRequest;
	std::shared_ptr<const dpcmc::AudioData>	mSource;
	uint64_t				mSourceId = 0;
	std::shared_ptr<const PreviewResult>	mResult;
	bool					mHasNewResult = false;
};
