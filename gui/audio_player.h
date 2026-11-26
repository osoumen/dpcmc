//
//  audio_player.h
//  dpcmc-gui
//
//  miniaudioによるモノラル波形の再生
//

#pragma once

#include <atomic>
#include <memory>
#include <mutex>
#include <string>
#include <vector>

struct ma_device;

class AudioPlayer {
public:
	AudioPlayer();
	~AudioPlayer();

	// 再生開始。startFrame から再生する
	bool play(std::shared_ptr<const std::vector<float>> buffer, double sampleRate, size_t startFrame);
	// 再生中のバッファを差し替える (同じサンプリングレートの場合は再生位置を維持する)
	void replaceBuffer(std::shared_ptr<const std::vector<float>> buffer, double sampleRate);
	void stop();

	bool isPlaying() const { return mPlaying.load(); }
	size_t position() const { return mPosition.load(); }
	double sampleRate() const { return mSampleRate; }

	void setLoop(bool loop) { mLoop.store(loop); }
	void setVolume(float volume) { mVolume.store(volume); }

	const std::string &lastError() const { return mLastError; }

private:
	static void dataCallback(ma_device *device, void *output, const void *input, unsigned int frameCount);
	void render(float *out, unsigned int frameCount);
	bool openDevice(double sampleRate);
	void closeDevice();

	ma_device				*mDevice = nullptr;
	double					mSampleRate = 0;
	std::mutex				mBufferMutex;
	std::shared_ptr<const std::vector<float>> mBuffer;
	std::atomic<size_t>		mPosition{0};
	std::atomic<bool>		mPlaying{false};
	std::atomic<bool>		mLoop{false};
	std::atomic<float>		mVolume{1.0f};
	std::string				mLastError;
};

// 実機の出力段に近いフィルタ (90Hz HPF, 440Hz HPF, 14kHz LPF) を掛ける
std::vector<float> applyNesOutputFilter(const std::vector<double> &in, double sampleRate);
std::vector<float> toFloat(const std::vector<double> &in, double gain = 1.0, double offset = 0.0);
