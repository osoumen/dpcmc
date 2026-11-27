//
//  dpcm_core.cpp
//  dpcmc
//
//  Created by osoumen on 2018/04/03.
//

#include "dpcm_core.h"

#include "FileRead.h"
#include "FileWrite.h"
#include "Stk.h"
#include <cassert>
#include <cmath>
#include <fstream>
#include <random>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

extern "C" {
	void rdft(int, int, double *, int *, double *);
}

namespace dpcmc {

namespace {

class NoiseShape {
public:
	NoiseShape(const double *coeff, int taps) {
		mCoeff = coeff;
		mTaps = taps;
		mErrPtr = 0;
		mErr.assign(taps, .0);
	}
	double getOutput() {
		double err = .0;
		for (int i=0; i < mTaps; ++i) {
			err += mCoeff[i] * mErr[(mErrPtr + i) % mTaps];
		}
		return err;
	}
	void inputSample(double sample) {
		mErrPtr--;
		if (mErrPtr < 0) {
			mErrPtr = mTaps - 1;
		}
		mErr[mErrPtr] = sample;
	}

private:
	const double		*mCoeff;
	int					mTaps;
	std::vector<double>	mErr;
	int					mErrPtr;
};

class Convolution {
public:
	Convolution(int filterLength, const double *filter)
	{
		m_filter_len = filterLength;
		m_fft_len = filterLength * 2;
		m_fft_n = 1;
		while ((2 << m_fft_n) < m_fft_len) {
			m_fft_n++;
		}
		int ip_len = 2 + (2 << ((m_fft_n - 1)/2));
		int w_len = 2 << (m_fft_n - 1);
		m_ip.assign(ip_len, 0);
		m_work.assign(w_len, .0);
		m_filter.assign(m_fft_len, .0);
		m_fft_buff.assign(m_fft_len, .0);
		m_filter_result.assign(m_fft_len, .0);

		m_ip[0] = 0;

		for (int i=0; i<m_filter_len; ++i) {
			m_filter[i] = filter[i] * (1.0 / m_filter_len);
		}
		rdft(m_fft_len, 1, m_filter.data(), m_ip.data(), m_work.data());
	}

	void convolve(double *in, int length)
	{
		assert(length <= m_filter_len);

		for (int i=0; i<length; ++i) {
			m_fft_buff[i] = in[i];
		}
		for (int i=length; i<m_fft_len; ++i) {
			m_fft_buff[i] = .0;
		}
		rdft(m_fft_len, 1, m_fft_buff.data(), m_ip.data(), m_work.data());
		m_fft_buff[0] *= m_filter[0];
		m_fft_buff[1] *= m_filter[1];
		for (int i=1; i<m_filter_len; ++i) {
			double realp = m_fft_buff[2*i] * m_filter[2*i] - m_fft_buff[2*i+1] * m_filter[2*i+1];
			double imagp = m_fft_buff[2*i] * m_filter[2*i+1] + m_fft_buff[2*i+1] * m_filter[2*i];
			m_fft_buff[2*i] = realp;
			m_fft_buff[2*i+1] = imagp;
		}
		rdft(m_fft_len, -1, m_fft_buff.data(), m_ip.data(), m_work.data());
		for (int i=0; i<m_fft_len; ++i) {
			m_filter_result[i] += m_fft_buff[i];
		}
		for (int i=0; i<length; ++i) {
			in[i] = m_filter_result[i];
		}
		for (int i=0; i<m_filter_len; ++i) {
			m_filter_result[i] = m_filter_result[i+m_filter_len];
			m_filter_result[i+m_filter_len] = .0;
		}
	}

private:
	int m_filter_len;
	int m_fft_n;
	int m_fft_len;
	std::vector<double> m_filter;
	std::vector<double> m_fft_buff;
	std::vector<double> m_filter_result;
	std::vector<int>	m_ip;
	std::vector<double> m_work;
};

struct NoiseShapeFilter {
	const double	*coeffs;
	int				taps;
	bool			is_iir;
};

const double s_ns_coeffs_flat[] = {
	.0
};
const double s_ns_coeffs_lp[] = {
	-7.0/16.0
};
const double s_ns_coeffs_hp[] = {
	7.0/16.0
};
const double s_ns_coeffs_notch[] = {
	0.3, -0.2, -0.1, -0.2, -0.1, 0.04
//		0.2, -0.15, -0.1, -0.05, -0.02
//		0.2, -0.1, -0.1, -0.1, -0.05
};

const NoiseShapeFilter s_ns_filter[] = {
	{ s_ns_coeffs_flat, 1, true },
	{ s_ns_coeffs_lp, 1, true },
	{ s_ns_coeffs_hp, 1, true },
	{ s_ns_coeffs_notch, 6, true },
};

const int num_ns_filters = sizeof(s_ns_filter) / sizeof(NoiseShapeFilter);

const int	resample_window_len = 256;
const double resample_stopband = 0.995;
const int	filter_window_len = 16384;

const double system_clock_rate_ntsc = 1789772.5;
const int sample_rate_cycles[kNumSampleRates] = {
	428, 380, 340, 320, 286, 254, 226, 214,
	190, 160, 142, 128, 106,  85,  72,  54,
};

#if _WIN32
const char *kDirectorySeparators = "\\/";
#else
const char *kDirectorySeparators = "/";
#endif

inline unsigned char dpcmBitMask(int x)
{
	return (0x01 << (x % 8));
}

double sinc(double p_x1)
{
	if ( p_x1==.0 ) return 1.0;
	else {
		double x1 = p_x1*M_PI;
		return (std::sin(x1)/x1);
	}
}

int resampleImpl(const std::vector<double> &src,
				 double srcRate,
				 std::vector<double> &dst,
				 int dstSamples,
				 double dstRate,
				 double stopband,
				 int window_len)
{
	int				half_window_len = window_len / 2;
	double			srcSteps = srcRate / dstRate;
	double			cutoffRate = (1.0/srcSteps) < stopband?(1.0/srcSteps)*stopband:stopband;
	int				dstSize = dstSamples;
	int				actualDstSize = static_cast<int>(src.size() / srcSteps);

	if ( actualDstSize < dstSize ) {
		dstSize = actualDstSize;
	}
	for (int i=0; i<dstSize; i++) {
		double	src_pos = i*srcSteps;
		double	dstSum = .0;
		for (int j=-half_window_len; j<half_window_len; j++) {
			int	src_index = static_cast<int>(std::floor(src_pos+0.5)) + j;
			if ((src_index >= 0) && (src_index < (int)src.size())) {
				double	x = src_index - src_pos;
				double	window_x = x/half_window_len + 1.0;
				if (window_x < 0.0)	window_x = 0.0;
				if (window_x > 2.0)	window_x = 2.0;
				double	window = 0.54 - 0.46 * std::cos(M_PI * window_x);
				double	value = src[src_index] * sinc(x*cutoffRate) * window;
				dstSum += value * cutoffRate;
			}
		}
		dst[i] = dstSum;
	}
	return dstSize;
}

void firLowpassFilter(const std::vector<double> &src,
					  std::vector<double> &dst,
					  double stopband,
					  double initial_value)
{
	int		half_window_len = filter_window_len / 2;
	std::vector<double>	coeff(filter_window_len);
	std::vector<double>	input(filter_window_len);

	// フィルタ作成
	for (int i=0; i<filter_window_len; ++i) {
		double	x = i - half_window_len;
		double	window_x = x/half_window_len + 1.0;
		double	window = 0.54 - 0.46 * std::cos(M_PI * window_x);
		coeff[i] = sinc(x * stopband) * window * stopband;
	}

	Convolution conv(filter_window_len, coeff.data());

	// initial_valueの反映
	for (int i=0; i<filter_window_len; ++i) {
		input[i] = initial_value;
	}
	conv.convolve(input.data(), filter_window_len);

	int src_index = 0;
	int dst_index = -half_window_len;

	while (dst_index < static_cast<int>(src.size())) {
		int input_len = static_cast<int>(src.size()) - src_index;
		if (input_len > filter_window_len) {
			input_len = filter_window_len;
		}
		if (input_len < 0) {
			input_len = 0;
		}
		for (int i=0; i<input_len; ++i) {
			input[i] = src[src_index + i];
		}
		for (int i=input_len; i<filter_window_len; ++i) {
			input[i] = 0;
		}
		conv.convolve(input.data(), filter_window_len);
		src_index += input_len;

		for (int i=0; i<filter_window_len; ++i) {
			if ((dst_index >= 0) && (dst_index < static_cast<int>(src.size()))) {
				dst[dst_index] = input[i];
			}
			dst_index++;
		}
	}
}

// 波形の中心位置を補正し、非線形DAC特性を補償する
void preprocessInputBuffer(std::vector<double> &preprocess_buff, double dst_rate,
						   const Params &params, std::vector<double> *envelope_out)
{
	const int src_frames = (int)preprocess_buff.size();
	// thresholdの補正
	double centerBiasLevelf = params.centerBiasLevel;
	if (params.linearityCorrection) {
		centerBiasLevelf = 128.0 * linearToDacCurve(centerBiasLevelf);
	}
	if (centerBiasLevelf > 63) {
		centerBiasLevelf -= 128;
	}
	double threshold_level = -centerBiasLevelf / 64.0;

	// 波形を下半分のみ残して半波整流する
	std::vector<double> rectify_buff(src_frames);
	for (int i=0; i<src_frames; ++i) {
		if (centerBiasLevelf >= 0) {
			if (preprocess_buff[i] >= threshold_level) {
				rectify_buff[i] = 0;
			}
			else {
				rectify_buff[i] = threshold_level - preprocess_buff[i];
			}
		}
		else {
			if (preprocess_buff[i] >= threshold_level) {
				rectify_buff[i] = preprocess_buff[i] - threshold_level;
			}
			else {
				rectify_buff[i] = 0;
			}
		}
	}

	// 先頭2048サンプルの平均値をとって初期値とする
	double start_sample = .0;
	{
		int window_len = (src_frames > 2048)?2048 : src_frames;
		for (int i=0; i<window_len; ++i) {
			start_sample += rectify_buff[i] / static_cast<double>(window_len);
		}
	}

	// DPCM変換後に近い波形になるように値が2/128ずつだけ変化するようにする
	{
		int now_sample = 2*static_cast<int>((params.initialVolume >= 0)?(params.initialVolume/2):(start_sample * 64.0));
		for (int i=0; i<src_frames; ++i) {
			double target = rectify_buff[i] * 128;
			if (threshold_level != 1.0) {
				target /= 1.0 - std::fabs(threshold_level);
			}
			if (target > now_sample) {
				now_sample += 2;
			}
			else {
				now_sample -= 2;
			}
			if (now_sample < 0) now_sample = 0;
			if (now_sample > 127) now_sample = 127;
			rectify_buff[i] = now_sample / 128.0;
		}
	}

	// ピーク&ホールド
	{
		double env = .0;
		double coeffRR = std::exp(-250.0 / dst_rate);
		for (int i=0; i<src_frames; ++i) {
			if (rectify_buff[i] >= env) {
				env = rectify_buff[i];
			}
			else {
				env *= coeffRR;
				env += (1.0 - coeffRR) * rectify_buff[i];
				rectify_buff[i] = env;
			}
		}
	}

	// 整流波形にLPFを掛けて可聴成分を除去
	std::vector<double> filtered_shifter_buff(src_frames);
	firLowpassFilter(rectify_buff,
					 filtered_shifter_buff,
					 20.0 / (dst_rate/2),
					 start_sample);
	// ゲイン調整
	for (int i=0; i<src_frames; ++i) {
		filtered_shifter_buff[i] *= 2.0;
	}
	if (envelope_out) {
		// エンベロープ波形
		envelope_out->resize(src_frames);
		for (int i=0; i<src_frames; ++i) {
			(*envelope_out)[i] = filtered_shifter_buff[i] * 0.5;
		}
	}

	// 平滑された整流波形を加算してゲイン調整
	for (int i=0; i<src_frames; ++i) {
		filtered_shifter_buff[i] *= params.slopeWeight;
		if (centerBiasLevelf >= 0) {
			preprocess_buff[i] += filtered_shifter_buff[i] - threshold_level;
		}
		else {
			preprocess_buff[i] += 2.0 - threshold_level - filtered_shifter_buff[i];
		}
		preprocess_buff[i] *= 0.5;		// シフトによって倍になったピークを1.0に落とす
	}

	// 非線形DAC特性の補正
	if (params.linearityCorrection) {
		for (int i=0; i<src_frames; ++i) {
			preprocess_buff[i] = 22368.0 / (128 * ((159.79 / (0.5771522095 * preprocess_buff[i])) - 100));
		}
	}
}

int encodeDpcm(const std::vector<double> &preprocess_buff, const int dpcm_initial_volume,
			   std::vector<uint8_t> &dpcm_buff, const Params &params)
{
	uint32_t src_frames = static_cast<uint32_t>(preprocess_buff.size());
	uint32_t dpcm_frames = ((src_frames + 127) / 128) * 128;
	dpcm_buff.assign(dpcm_frames / 8, 0);

	int noiseshapeMode = params.noiseShapeMode;
	if (noiseshapeMode >= num_ns_filters) noiseshapeMode = num_ns_filters - 1;
	if (noiseshapeMode < 0) noiseshapeMode = 0;
	const int ditherMode = params.ditherMode;

	const double *ns_coeff = s_ns_filter[noiseshapeMode].coeffs;
	int ns_taps = s_ns_filter[noiseshapeMode].taps;
	bool is_iir = s_ns_filter[noiseshapeMode].is_iir;
	NoiseShape noiseShape(ns_coeff, ns_taps);

	const double noisefilter_coeff[] = {0.5};
	NoiseShape noiseFilter(noisefilter_coeff, 1);
	std::mt19937 rand_gen;
	int now_sample = dpcm_initial_volume;
	for (size_t i=0; i<dpcm_frames; ++i) {
		dpcm_buff[i / 8] &= ~dpcmBitMask((int)i);
		double original_sample = (i < src_frames)?
				(preprocess_buff[i]*128.0):params.centerBiasLevel;
		double target_sample = original_sample;

		// クリッピング
		if (original_sample > 126) original_sample = 126.;
		if (original_sample < 0) original_sample = .0;

		// ディザ
		if (ditherMode > 0) {
			if (ditherMode == 1) {
				// ディザ(RPDF)
				double noise = rand_gen();
				noise /= (double)0x80000000;
				noise -= 1.0;
				noise *= 0.5;
				target_sample += noise;
			}
			else {
				// ディザ(TPDF)
				double noise = .0;
				noise += (rand_gen() / (double)0x80000000);
				noise += (rand_gen() / (double)0x80000000);
				noise -= 2.0;
				noise *= 0.25;
				if (ditherMode == 3) {
					noise -= noiseFilter.getOutput();
					noiseFilter.inputSample(noise);
				}
				target_sample += noise;
			}
		}
		// ノイズシェーピング
		double dt = noiseShape.getOutput();
		if (is_iir) {
			target_sample -= dt;
			dt = .0;
		}
		else {
			target_sample += dt;
		}

		// 出力ビットと量子化誤差を求める
		if (target_sample >= now_sample) {
			dpcm_buff[i / 8] |= dpcmBitMask((int)i);
			if (now_sample <= 125) {
				now_sample += 2;
			}
		}
		else {
			if (now_sample >= 2) {
				now_sample -= 2;
			}
		}
		noiseShape.inputSample(now_sample - original_sample - dt);
	}

	return dpcm_frames;
}

}	// namespace

double sampleRateValue(int index)
{
	if (index < 0) index = 0;
	if (index >= kNumSampleRates) index = kNumSampleRates - 1;
	return system_clock_rate_ntsc / sample_rate_cycles[index];
}

double linearToDacCurve(double input)
{
	return (159.79 / ((22638.0 / input) + 100)) / 0.5771522095;
}

bool loadAudioFile(const std::string &path, AudioData &out, std::string *error)
{
	stk::FileRead in_file;
	try {
		in_file.open(path);
	}
	catch (stk::StkError &err) {
		if (error) *error = "can not open file: " + path;
		return false;
	}

	uint32_t in_frames = static_cast<uint32_t>(in_file.fileSize());
	unsigned int channels = in_file.channels();
	stk::StkFrames filebuff(in_frames, channels);
	try {
		in_file.read(filebuff, 0, false);
	}
	catch (stk::StkError &err) {
		if (error) *error = "can not read file: " + path;
		return false;
	}

	// float型フォーマットに変換する
	double normalize_gain = 1.0;
	if (in_file.format() == stk::FileRead::STK_SINT8) {
		normalize_gain = 128.0;
	}
	if (in_file.format() == stk::FileRead::STK_SINT16) {
		normalize_gain = 32768.0;
	}
	if (in_file.format() == stk::FileRead::STK_SINT24) {
		normalize_gain = 8388608.0;
	}
	if (in_file.format() == stk::FileRead::STK_SINT32) {
		normalize_gain = 2147483648.0;
	}

	out.channels = channels;
	out.sampleRate = in_file.fileRate();
	out.samples.resize(static_cast<size_t>(in_frames) * channels);
	for (size_t i=0; i<out.samples.size(); ++i) {
		out.samples[i] = filebuff[i] / normalize_gain;
	}
	return true;
}

std::vector<double> mixToMono(const AudioData &audio, double gain)
{
	const size_t frames = audio.frames();
	const unsigned int channels = audio.channels;
	std::vector<double> mono(frames, .0);
	for (size_t i=0; i<frames; ++i) {
		for (unsigned int ch=0; ch<channels; ++ch) {
			mono[i] += (audio.samples[i*channels + ch] / channels) * gain;
		}
	}
	return mono;
}

std::vector<double> resample(const std::vector<double> &src, double srcRate, double dstRate)
{
	int dst_frames = static_cast<int>(src.size() * dstRate / srcRate + 1);
	std::vector<double> dst(dst_frames, .0);
	dst_frames = resampleImpl(src, srcRate, dst, dst_frames, dstRate,
							  resample_stopband, resample_window_len);
	dst.resize(dst_frames);
	return dst;
}

std::vector<double> prepareFullInput(const AudioData &audio, const Params &params)
{
	std::vector<double> mono = mixToMono(audio, params.gain);
	if (params.noResampling) {
		return mono;
	}
	return resample(mono, audio.sampleRate, sampleRateValue(params.sampleRateIndex));
}

void trimRange(size_t totalFrames, const Params &params, size_t &first, size_t &last)
{
	const double rate = sampleRateValue(params.sampleRateIndex);
	auto toFrame = [totalFrames, rate](double seconds) -> size_t {
		if (!(seconds > 0)) return 0;
		double frame = std::floor(seconds * rate + 0.5);
		if (frame >= static_cast<double>(totalFrames)) return totalFrames;
		return static_cast<size_t>(frame);
	};
	first = toFrame(params.startSeconds);
	last = (params.endSeconds < 0) ? totalFrames : toFrame(params.endSeconds);
	if (last < first) {
		last = first;
	}
}

std::vector<double> trimInput(const std::vector<double> &fullInput, const Params &params)
{
	size_t first, last;
	trimRange(fullInput.size(), params, first, last);
	if (first == 0 && last == fullInput.size()) {
		return fullInput;
	}
	return std::vector<double>(fullInput.begin() + first, fullInput.begin() + last);
}

std::vector<double> prepareInput(const AudioData &audio, const Params &params)
{
	return trimInput(prepareFullInput(audio, params), params);
}

ConvertResult convert(const std::vector<double> &input, const Params &params, bool computeEnvelope)
{
	ConvertResult result;
	result.sampleRate = sampleRateValue(params.sampleRateIndex);
	result.srcFrames = static_cast<int>(input.size());
	result.input = input;
	if (input.empty()) {
		result.initialVolume = (params.initialVolume >= 0) ? 2*(params.initialVolume/2) : 0;
		return result;
	}

	// 波形の前処理を行う
	result.preprocessed = input;
	preprocessInputBuffer(result.preprocessed, result.sampleRate, params,
						  computeEnvelope ? &result.envelope : nullptr);

	// DPCM変換の開始
	int dpcm_initial_volume = 2*static_cast<int>((params.initialVolume >= 0)?(params.initialVolume/2):(result.preprocessed[0] * 64.0));
	if (dpcm_initial_volume < 0) {
		dpcm_initial_volume = 0;
	}
	result.initialVolume = dpcm_initial_volume;
	// サイズは16byte=128sample境界に合うように切り上げ
	result.dpcmFrames = encodeDpcm(result.preprocessed, dpcm_initial_volume, result.dpcm, params);

	result.maxVolume = decodeDpcm(result.dpcm.data(), result.dpcmFrames, dpcm_initial_volume,
								  params.centerBiasLevel, result.decoded);
	return result;
}

int decodeDpcm(const uint8_t *dpcm, int dpcmFrames, int initialVolume, int biasLevel,
			   std::vector<double> &out)
{
	int volume_max = 0;

	out.resize(dpcmFrames);
	int now_sample = initialVolume;
	const double bias = linearToDacCurve(biasLevel);
	for (int i=0; i<dpcmFrames; ++i) {
		if (dpcm[i / 8] & dpcmBitMask(i)) {
			if (now_sample <= 125) {
				now_sample += 2;
			}
		}
		else {
			if (now_sample >= 2) {
				now_sample -= 2;
			}
		}

		if (volume_max < now_sample) {
			volume_max = now_sample;
		}

		// 実機非線形特性
		out[i] = linearToDacCurve(now_sample) - bias;
	}
	return volume_max;
}

std::string fileNameDeletingDirectory(const std::string &path)
{
	// パス除去処理
	auto pos = path.find_last_of(kDirectorySeparators);
	if (pos == std::string::npos) {
		return path;
	}
	return path.substr(pos + 1);
}

std::string fileNameDeletingExt(const std::string &path)
{
	// 拡張子除去処理
	auto extPos = path.find_last_of('.');
	auto sepPos = path.find_last_of(kDirectorySeparators);
	if (extPos == std::string::npos ||
		(sepPos != std::string::npos && extPos < sepPos)) {
		return path;
	}
	return path.substr(0, extPos);
}

std::string dmcFileName(const std::string &inputPath, int initialVolume)
{
	return fileNameDeletingExt(inputPath) + "_i" + std::to_string(initialVolume) + ".dmc";
}

bool writeDmcFile(const std::string &path, const std::vector<uint8_t> &dpcm, std::string *error)
{
	std::ofstream ofs(path, std::ios::out|std::ios::binary|std::ios::trunc);
	if (!ofs) {
		if (error) *error = "can not open file: " + path;
		return false;
	}
	ofs.write(reinterpret_cast<const char *>(dpcm.data()), dpcm.size());
	if (!ofs) {
		if (error) *error = "can not write file: " + path;
		return false;
	}
	return true;
}

bool writeWavFile(const std::string &path, const std::vector<double> &samples, double sampleRate,
				  std::string *error)
{
	try {
		stk::StkFrames buff(static_cast<unsigned int>(samples.size()), 1);
		for (size_t i=0; i<samples.size(); ++i) {
			buff[i] = samples[i];
		}
		buff.setDataRate(sampleRate);
		// FileWrite はヘッダのサンプリングレートに Stk::sampleRate() を使う
		stk::Stk::setSampleRate(sampleRate);
		stk::FileWrite outfile(path);
		outfile.write(buff);
	}
	catch (stk::StkError &err) {
		if (error) *error = "can not open file: " + path;
		return false;
	}
	return true;
}

}	// namespace dpcmc
