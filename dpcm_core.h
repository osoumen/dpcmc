//
//  dpcm_core.h
//  dpcmc
//
//  CLI版・GUI版で共有するDPCM変換処理
//

#pragma once

#include <cstdint>
#include <string>
#include <vector>

namespace dpcmc {

enum DitherMode {
	kDitherOff = 0,
	kDitherRectangle = 1,
	kDitherTriangle = 2,
	kDitherHighpassTriangle = 3,
	kNumDitherModes = 4,
};

enum NoiseShapeMode {
	kNoiseShapeOff = 0,
	kNoiseShapeLowpass = 1,
	kNoiseShapeHighpass = 2,
	kNoiseShapeEqualLoudness = 3,
	kNoiseShapeNumModes = 4,
};

const int kNumSampleRates = 16;
// DPCMで扱える最大サイズ(バイト)  $4013 = 255 -> 255*16+1
const int kMaxDpcmBytes = 4081;

struct Params {
	double	gain = 1.0;					// -g
	int		initialVolume = -1;			// -i (負の値で自動)
	int		centerBiasLevel = 64;		// -c
	double	slopeWeight = 1.0;			// -w
	int		sampleRateIndex = 15;		// -r
	bool	noResampling = false;		// -n
	int		ditherMode = kDitherHighpassTriangle;		// -d
	int		noiseShapeMode = kNoiseShapeEqualLoudness;	// -s
	bool	linearityCorrection = true;	// -l で false
	// 変換範囲 (秒)。出力サンプリングレートでの時間で指定する
	// (-n の場合は入力サンプルを出力レートで再生したときの時間になる)
	double	startSeconds = 0;			// -b
	double	endSeconds = -1;			// -t (負の値でファイルの最後まで)
};

// 読み込んだオーディオファイル(チャンネルインターリーブ, -1.0..1.0に正規化済み)
struct AudioData {
	std::vector<double>	samples;
	unsigned int		channels = 0;
	double				sampleRate = 0;
	size_t frames() const { return channels ? samples.size() / channels : 0; }
};

struct ConvertResult {
	double					sampleRate = 0;		// 出力サンプリングレート
	int						srcFrames = 0;		// 入力サンプル数(パディング前)
	int						dpcmFrames = 0;		// パディング後のサンプル数(=ビット数)
	int						initialVolume = 0;
	int						maxVolume = 0;
	std::vector<uint8_t>	dpcm;				// dmcファイルの内容
	std::vector<double>		input;				// サンプリングレート変換後の入力波形
	std::vector<double>		envelope;			// 検出されたエンベロープ波形
	std::vector<double>		preprocessed;		// 中心位置の補正された波形(0..1 = DPCM値0..128)
	std::vector<double>		decoded;			// 復号波形(実機DAC特性, 中心値を0とする)
};

double sampleRateValue(int index);

// 実機DACの非線形特性 (DPCM値0..127 -> 出力)
double linearToDacCurve(double input);

// エラー時は例外の代わりに false を返し、errorに理由を入れる
bool loadAudioFile(const std::string &path, AudioData &out, std::string *error = nullptr);

// チャンネルを平均してモノラル化し、gainを掛ける
std::vector<double> mixToMono(const AudioData &audio, double gain);

// 窓付きsincによるサンプリングレート変換
std::vector<double> resample(const std::vector<double> &src, double srcRate, double dstRate);

// 範囲指定を除き、モノラル化とサンプリングレート変換を行う
std::vector<double> prepareFullInput(const AudioData &audio, const Params &params);

// 変換範囲をサンプル位置 [first, last) に変換する (サンプリングレートは出力レート)
void trimRange(size_t totalFrames, const Params &params, size_t &first, size_t &last);
std::vector<double> trimInput(const std::vector<double> &fullInput, const Params &params);

// prepareFullInput の後、変換範囲を切り出す
std::vector<double> prepareInput(const AudioData &audio, const Params &params);

// 出力サンプリングレートに変換済みの波形をDPCMに変換する
// computeEnvelope が false の場合 envelope は空になる
ConvertResult convert(const std::vector<double> &input, const Params &params, bool computeEnvelope = false);

// DPCMデータを復号する
// 戻り値は最大のDPCM値
int decodeDpcm(const uint8_t *dpcm, int dpcmFrames, int initialVolume, int biasLevel,
			   std::vector<double> &out);

// ファイル名ユーティリティ
std::string fileNameDeletingDirectory(const std::string &path);
std::string fileNameDeletingExt(const std::string &path);
// 出力dmcファイル名 (入力ファイル名から拡張子を除き _i<初期値>.dmc を付ける)
std::string dmcFileName(const std::string &inputPath, int initialVolume);

bool writeDmcFile(const std::string &path, const std::vector<uint8_t> &dpcm, std::string *error = nullptr);
bool writeWavFile(const std::string &path, const std::vector<double> &samples, double sampleRate,
				  std::string *error = nullptr);

}	// namespace dpcmc
