//
//  conversion_worker.cpp
//  dpcmc-gui
//

#include "conversion_worker.h"

#include <algorithm>
#include <chrono>

namespace {

double levelToDac(double level)
{
	if (level < 0) level = 0;
	if (level > 127) level = 127;
	return dpcmc::linearToDacCurve(level);
}

}	// namespace

ConversionWorker::ConversionWorker()
{
	mThread = std::thread(&ConversionWorker::run, this);
}

ConversionWorker::~ConversionWorker()
{
	{
		std::lock_guard<std::mutex> lock(mMutex);
		mQuit = true;
	}
	mCond.notify_all();
	mThread.join();
}

void ConversionWorker::setSource(std::shared_ptr<const dpcmc::AudioData> audio, uint64_t sourceId)
{
	std::lock_guard<std::mutex> lock(mMutex);
	mSource = std::move(audio);
	mSourceId = sourceId;
	mResult.reset();
	mHasNewResult = false;
	mHasRequest = false;
}

void ConversionWorker::request(const dpcmc::Params &params)
{
	{
		std::lock_guard<std::mutex> lock(mMutex);
		mRequest = params;
		mHasRequest = true;
	}
	mCond.notify_all();
}

bool ConversionWorker::poll(std::shared_ptr<const PreviewResult> &out)
{
	std::lock_guard<std::mutex> lock(mMutex);
	if (!mHasNewResult) {
		return false;
	}
	mHasNewResult = false;
	out = mResult;
	return true;
}

bool ConversionWorker::busy() const
{
	std::lock_guard<std::mutex> lock(mMutex);
	return mBusy || mHasRequest;
}

void ConversionWorker::run()
{
	// サンプリングレート変換は重いので、関係するパラメータが変わらない限り再利用する
	uint64_t			cachedSourceId = 0;
	dpcmc::Params		cachedParams;
	bool				cacheValid = false;
	std::vector<double>	cachedFullInput;

	for (;;) {
		dpcmc::Params params;
		std::shared_ptr<const dpcmc::AudioData> source;
		uint64_t sourceId;
		{
			std::unique_lock<std::mutex> lock(mMutex);
			mCond.wait(lock, [this] { return mQuit || mHasRequest; });
			if (mQuit) {
				return;
			}
			params = mRequest;
			source = mSource;
			sourceId = mSourceId;
			mHasRequest = false;
			mBusy = true;
		}
		if (!source) {
			std::lock_guard<std::mutex> lock(mMutex);
			mBusy = false;
			continue;
		}

		auto start = std::chrono::steady_clock::now();

		bool reuse = cacheValid && cachedSourceId == sourceId &&
			cachedParams.gain == params.gain &&
			cachedParams.noResampling == params.noResampling &&
			(params.noResampling || cachedParams.sampleRateIndex == params.sampleRateIndex);
		if (!reuse) {
			// CLI版と同じ手順で処理するので、同じパラメータなら同じ結果になる
			cachedFullInput = dpcmc::prepareFullInput(*source, params);
			cachedSourceId = sourceId;
			cachedParams = params;
			cacheValid = true;
		}

		auto result = std::make_shared<PreviewResult>();
		result->sourceId = sourceId;
		result->params = params;
		size_t first, last;
		dpcmc::trimRange(cachedFullInput.size(), params, first, last);
		result->offsetSeconds = first / dpcmc::sampleRateValue(params.sampleRateIndex);
		result->convert = dpcmc::convert(dpcmc::trimInput(cachedFullInput, params), params, true);

		const dpcmc::ConvertResult &conv = result->convert;
		const double bias = levelToDac(params.centerBiasLevel);
		result->fullInputDisplay.resize(cachedFullInput.size());
		for (size_t i=0; i<cachedFullInput.size(); ++i) {
			result->fullInputDisplay[i] = bias + cachedFullInput[i] * 0.5;
		}
		result->inputDisplay.resize(conv.input.size());
		for (size_t i=0; i<conv.input.size(); ++i) {
			// 入力振幅1.0はDPCMの64段階分(=DAC出力の約半分)に相当する
			result->inputDisplay[i] = bias + conv.input[i] * 0.5;
		}
		result->targetDisplay.resize(conv.preprocessed.size());
		for (size_t i=0; i<conv.preprocessed.size(); ++i) {
			result->targetDisplay[i] = levelToDac(conv.preprocessed[i] * 128.0);
		}
		result->outputDisplay.resize(conv.decoded.size());
		for (size_t i=0; i<conv.decoded.size(); ++i) {
			result->outputDisplay[i] = conv.decoded[i] + bias;
		}

		result->computeSeconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();

		std::lock_guard<std::mutex> lock(mMutex);
		mBusy = false;
		// 処理中にソースが差し替えられていたら結果を捨てる
		if (sourceId == mSourceId) {
			mResult = result;
			mHasNewResult = true;
		}
	}
}
