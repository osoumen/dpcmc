//
//  audio_player.cpp
//  dpcmc-gui
//

#define MINIAUDIO_IMPLEMENTATION
#define MA_NO_DECODING
#define MA_NO_ENCODING
#define MA_NO_GENERATION
#include "miniaudio.h"

#include "audio_player.h"

#include <cmath>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

AudioPlayer::AudioPlayer()
{
}

AudioPlayer::~AudioPlayer()
{
	closeDevice();
}

void AudioPlayer::dataCallback(ma_device *device, void *output, const void *, unsigned int frameCount)
{
	static_cast<AudioPlayer *>(device->pUserData)->render(static_cast<float *>(output), frameCount);
}

void AudioPlayer::render(float *out, unsigned int frameCount)
{
	for (unsigned int i=0; i<frameCount; ++i) {
		out[i] = 0;
	}
	if (!mPlaying.load()) {
		return;
	}
	// オーディオスレッドはブロックさせない
	std::unique_lock<std::mutex> lock(mBufferMutex, std::try_to_lock);
	if (!lock.owns_lock() || !mBuffer) {
		return;
	}
	const std::vector<float> &buf = *mBuffer;
	const float volume = mVolume.load();
	size_t pos = mPosition.load();
	for (unsigned int i=0; i<frameCount; ++i) {
		if (pos >= buf.size()) {
			if (mLoop.load() && !buf.empty()) {
				pos = 0;
			}
			else {
				mPlaying.store(false);
				break;
			}
		}
		out[i] = buf[pos++] * volume;
	}
	mPosition.store(pos);
}

bool AudioPlayer::openDevice(double sampleRate)
{
	if (mDevice && mSampleRate == sampleRate) {
		return true;
	}
	closeDevice();

	ma_device_config config = ma_device_config_init(ma_device_type_playback);
	config.playback.format = ma_format_f32;
	config.playback.channels = 1;
	config.sampleRate = static_cast<ma_uint32>(std::lround(sampleRate));
	config.dataCallback = &AudioPlayer::dataCallback;
	config.pUserData = this;

	mDevice = new ma_device;
	if (ma_device_init(nullptr, &config, mDevice) != MA_SUCCESS) {
		delete mDevice;
		mDevice = nullptr;
		mLastError = "Failed to open audio device.";
		return false;
	}
	if (ma_device_start(mDevice) != MA_SUCCESS) {
		ma_device_uninit(mDevice);
		delete mDevice;
		mDevice = nullptr;
		mLastError = "Failed to start audio device.";
		return false;
	}
	mSampleRate = sampleRate;
	return true;
}

void AudioPlayer::closeDevice()
{
	if (mDevice) {
		ma_device_uninit(mDevice);
		delete mDevice;
		mDevice = nullptr;
	}
	mSampleRate = 0;
}

bool AudioPlayer::play(std::shared_ptr<const std::vector<float>> buffer, double sampleRate, size_t startFrame)
{
	mPlaying.store(false);
	if (!buffer || buffer->empty()) {
		return false;
	}
	if (startFrame >= buffer->size()) {
		startFrame = 0;
	}
	{
		std::lock_guard<std::mutex> lock(mBufferMutex);
		mBuffer = std::move(buffer);
		mPosition.store(startFrame);
	}
	if (!openDevice(sampleRate)) {
		return false;
	}
	mPlaying.store(true);
	return true;
}

void AudioPlayer::replaceBuffer(std::shared_ptr<const std::vector<float>> buffer, double sampleRate)
{
	if (!mPlaying.load()) {
		return;
	}
	if (sampleRate != mSampleRate) {
		// サンプリングレートが変わった場合は時間位置を合わせて再生し直す
		double t = mSampleRate > 0 ? position() / mSampleRate : 0;
		play(std::move(buffer), sampleRate, static_cast<size_t>(t * sampleRate));
		return;
	}
	std::lock_guard<std::mutex> lock(mBufferMutex);
	mBuffer = std::move(buffer);
}

void AudioPlayer::stop()
{
	mPlaying.store(false);
}

std::vector<float> applyNesOutputFilter(const std::vector<double> &in, double sampleRate)
{
	// 1次フィルタ係数
	auto hpCoeff = [sampleRate](double fc) {
		double rc = 1.0 / (2.0 * M_PI * fc);
		double dt = 1.0 / sampleRate;
		return rc / (rc + dt);
	};
	auto lpCoeff = [sampleRate](double fc) {
		double rc = 1.0 / (2.0 * M_PI * fc);
		double dt = 1.0 / sampleRate;
		return dt / (rc + dt);
	};
	const double a90 = hpCoeff(90.0);
	const double a440 = hpCoeff(440.0);
	const double b14k = lpCoeff(14000.0);

	std::vector<float> out(in.size());
	if (in.empty()) {
		return out;
	}
	// 先頭のDC成分によるクリックを避けるため、最初のサンプルを基準にする
	double prevIn1 = in[0], prevOut1 = 0;
	double prevIn2 = 0, prevOut2 = 0;
	double lp = 0;
	for (size_t i=0; i<in.size(); ++i) {
		double x = in[i];
		double y1 = a90 * (prevOut1 + x - prevIn1);
		prevIn1 = x; prevOut1 = y1;
		double y2 = a440 * (prevOut2 + y1 - prevIn2);
		prevIn2 = y1; prevOut2 = y2;
		lp += b14k * (y2 - lp);
		out[i] = static_cast<float>(lp);
	}
	return out;
}

std::vector<float> toFloat(const std::vector<double> &in, double gain, double offset)
{
	std::vector<float> out(in.size());
	for (size_t i=0; i<in.size(); ++i) {
		out[i] = static_cast<float>((in[i] - offset) * gain);
	}
	return out;
}
