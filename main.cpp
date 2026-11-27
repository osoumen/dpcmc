//
//  main.c
//  dpcmc
//
//  Created by osoumen on 2018/04/03.
//  Copyright © 2018年 test. All rights reserved.
//

#include "dpcm_core.h"
#include "Stk.h"
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <list>

double wave_gain = 1.0;
int force_initial_volume = -1;
double shifter_weight = 1.0;
int sample_rate_ind = 15;
bool use_linearity_correction = true;
bool help_mode = false;
int dither_mode = 3;
int noise_shape_mode = 3;
int center_bias_level = 64;
bool no_resampling = false;
double start_seconds = 0;
double end_seconds = -1;

bool output_envelope = false;
bool output_preprocessed = false;
bool output_encoded_wav = false;

inline double dpcmSampleRateValue(int value) {
	return dpcmc::sampleRateValue(value);
}

static dpcmc::Params currentParams()
{
	dpcmc::Params params;
	params.gain = wave_gain;
	params.initialVolume = force_initial_volume;
	params.centerBiasLevel = center_bias_level;
	params.slopeWeight = shifter_weight;
	params.sampleRateIndex = sample_rate_ind;
	params.noResampling = no_resampling;
	params.ditherMode = dither_mode;
	params.noiseShapeMode = noise_shape_mode;
	params.linearityCorrection = use_linearity_correction;
	params.startSeconds = start_seconds;
	params.endSeconds = end_seconds;
	return params;
}

// 途中経過の波形を、カレントフォルダに <入力ファイル名><suffix>.wav として書き出す
static int outputBufferToFile(const std::string &in_file_name, const std::vector<double> &buff,
							  const std::string &fnameSuffix, double sampleRate, bool clip)
{
	std::vector<double> out = buff;
	if (clip) {
		for (auto &v : out) {
			if (v > 1.0) v = 1.0;
			if (v < -1.0) v = -1.0;
		}
	}
	std::string out_fname = dpcmc::fileNameDeletingExt(in_file_name) + fnameSuffix;
	std::string error;
	if (!dpcmc::writeWavFile(out_fname, out, sampleRate, &error)) {
		std::cout << error << std::endl;
		return 1;
	}
	return 0;
}

int processDmcInputFile(const std::string &in_file_path)
{
	std::ifstream ifs(in_file_path, std::ios::in | std::ios::binary);
	if (!ifs) {
		std::cout << "can not open file: " << in_file_path << std::endl;
		exit(1);
	}
	std::vector<uint8_t> dpcm((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());

	// wavファイル出力
	std::string in_file_name = dpcmc::fileNameDeletingDirectory(in_file_path);
	double rate = dpcmSampleRateValue(sample_rate_ind);
	stk::Stk::setSampleRate(rate);
	std::vector<double> decoded;
	dpcmc::decodeDpcm(dpcm.data(), (int)dpcm.size()*8, force_initial_volume, center_bias_level, decoded);
	outputBufferToFile(in_file_name, decoded, "_dpcm", rate, false);
	return 0;
}

int processInputFile(const std::string &in_file_path)
{
	std::string in_file_name = dpcmc::fileNameDeletingDirectory(in_file_path);

	std::cout << "----------------------------------" << std::endl;
	std::cout << "input file: " << in_file_path << std::endl;

	// 入力ファイルを読み込む
	dpcmc::AudioData audio;
	std::string error;
	if (!dpcmc::loadAudioFile(in_file_path, audio, &error)) {
		std::cout << error << std::endl;
		exit(1);
	}
	if (audio.channels > 1) {
		std::cout << "convert " << audio.channels << " channels to mono." << std::endl;
	}

	// 目的のDPCMのサンプリングレートに変換
	const dpcmc::Params params = currentParams();
	double dst_rate = dpcmSampleRateValue(sample_rate_ind);
	if (no_resampling) {
		std::cout << "no resampling." << std::endl;
	}
	else {
		std::cout << "resample " << audio.sampleRate << "Hz to " << dst_rate << "Hz" << std::endl;
	}
	std::vector<double> input = dpcmc::prepareInput(audio, params);
	if (input.empty()) {
		std::cout << "the range to convert is empty." << std::endl;
		exit(1);
	}

	// stkの動作サンプリングレートを変更する
	stk::Stk::setSampleRate(dst_rate);

	dpcmc::ConvertResult result = dpcmc::convert(input, params, output_envelope);

	if (output_envelope) {
		// エンベロープ波形
		outputBufferToFile(in_file_name, result.envelope, "_envelope", dst_rate, true);
	}
	if (output_preprocessed) {
		// 中心補正済み波形を出力
		outputBufferToFile(in_file_name, result.preprocessed, "_processed", dst_rate, true);
	}
	if (output_encoded_wav) {
		// 復号した波形を出力
		outputBufferToFile(in_file_name, result.decoded, "_dpcm", dst_rate, false);
	}

	// dmcファイル出力
	std::string outfname = dpcmc::dmcFileName(in_file_name, result.initialVolume);
	std::cout << "output dmc file: " << outfname << std::endl;
	if (!dpcmc::writeDmcFile(outfname, result.dpcm, &error)) {
		std::cout << error << std::endl;
		exit(1);
	}

	std::cout << result.dpcmFrames/8 << " bytes";
	std::cout << "(" << result.srcFrames << "samples+" << (result.dpcmFrames - result.srcFrames) << "samples padding)" << std::endl;
	std::cout << "initial volume: " << result.initialVolume << std::endl;
	std::cout << "max volume: " << result.maxVolume << std::endl;

	return 0;
}

int main(int argc, char * argv[])
{
	std::list<std::string> in_file_list;

	bool dmc2wav_mode = false;
	
	// コマンドラインオプションを処理する
	for (int i=1; i<argc; ++i) {
		if (argv[i][0] == '-') {
			switch (argv[i][1]) {
				case 'g':
					wave_gain = std::stod(&argv[i][2]);
					break;
					
				case 'i':
					force_initial_volume = std::stoi(&argv[i][2]);
					if (force_initial_volume > 127) help_mode = true;
					if (force_initial_volume < 0) help_mode = true;
					break;
					
				case 'c':
					center_bias_level = std::stoi(&argv[i][2]);
					if (center_bias_level > 127) help_mode = true;
					if (center_bias_level < 0) help_mode = true;
					break;

				case 'w':
					shifter_weight = std::stod(&argv[i][2]);
					break;
					
				case 'r':
					sample_rate_ind = std::stoi(&argv[i][2]);
					if (sample_rate_ind > 15 || sample_rate_ind < 0) {
						help_mode = true;
					}
					break;
					
				case 'n':
					no_resampling = true;
					break;
				case 'b':
					start_seconds = std::stod(&argv[i][2]);
					if (start_seconds < 0) help_mode = true;
					break;
				case 't':
					end_seconds = std::stod(&argv[i][2]);
					if (end_seconds < 0) help_mode = true;
					break;
					
				case 'd':
					dither_mode = std::stoi(&argv[i][2]);
					if (dither_mode < 0 || dither_mode > 3) {
						help_mode = true;
					}
					break;
					
				case 's':
					noise_shape_mode = std::stoi(&argv[i][2]);
					if (noise_shape_mode < 0 || noise_shape_mode > 3) {
						help_mode = true;
					}
					break;

				case 'l':
					use_linearity_correction = false;
					break;
					
				case 'e':
					output_envelope = true;
					break;
					
				case 'p':
					output_preprocessed = true;
					break;

				case 'o':
					output_encoded_wav = true;
					break;

				case 'h':
					help_mode = true;
					break;
					
				case 'f':
					dmc2wav_mode = true;
					break;
					
				default:
					std::cout << "Invalid option: " << argv[i] << std::endl;
					help_mode = true;
					break;
			}
		}
		else {
			std::string path(argv[i]);
			in_file_list.push_back(path);
		}
	}
	
	if (help_mode || (in_file_list.size() == 0)) {
		std::cout << "Usage: dpcmc [options] <input> .." << std::endl;
		std::cout << "<input> supports uncompressed WAV, AIFF/AIFC, SND (AU), MAT-file (Matlab)" << std::endl;
		std::cout << "Options:" << std::endl;
		std::cout << "  -g[gain]   Input volume(default:gain=1.0)" << std::endl;
		std::cout << "  -i[0..127] Initial volume(default:auto)" << std::endl;
		std::cout << "  -c[0..127] Center bias level(default:64)" << std::endl;
		std::cout << "  -w[weight] Slope weight(default:weight=1.0)" << std::endl;
		std::cout << "  -r[rate]   Output sampling rate(default:15) rate:" << std::endl;
		for (int i=0; i<16; ++i) {
			if ((i % 4) == 0) {
				std::cout << "                 ";
			}
			if (i < 10) {
				std::cout << " ";
			}
			std::cout << i << ":" << std::showpoint << dpcmSampleRateValue(i) << "Hz ";
			if ((i % 4) == 3) {
				std::cout << std::endl;
			}
		}
		std::cout << "  -n         No resampling" << std::endl;
		std::cout << "  -b[sec]    Start of the range to convert, in seconds(default:0)" << std::endl;
		std::cout << "  -t[sec]    End of the range to convert, in seconds(default:end of file)" << std::endl;
		std::cout << "  -d[mode]   Dither mode:" << std::endl;
		std::cout << "                 0 : off" << std::endl;
		std::cout << "                 1 : Rectangle" << std::endl;
		std::cout << "                 2 : Triangle" << std::endl;
		std::cout << "                 3 : Highpassed Triangle(default)" << std::endl;
		std::cout << "  -s[mode]   Noise shaping mode:" << std::endl;
		std::cout << "                 0 : off" << std::endl;
		std::cout << "                 1 : Lowpass" << std::endl;
		std::cout << "                 2 : Highpass" << std::endl;
		std::cout << "                 3 : equal-loudness(default)" << std::endl;
		std::cout << "  -l         Disable correction of linearity(default:enable)" << std::endl;
		std::cout << "  -e         Output envelope to wav file(default:off)" << std::endl;
		std::cout << "  -p         Output preprocessed waveform to wav file(default:off)" << std::endl;
		std::cout << "  -o         Output waveform after encode to wav file(default:off)" << std::endl;
		std::cout << "  -f         Convert dmc to wav file" << std::endl;
		std::cout << "  -h         Show this help" << std::endl;
		exit(0);
	}
	
	if (dmc2wav_mode) {
		if (force_initial_volume < 0) {
			force_initial_volume = 64;
		}
		
		std::for_each(in_file_list.cbegin(), in_file_list.cend(), [](std::string in_file_path) {
			processDmcInputFile(in_file_path);
		});
	}
	else {
		std::cout << "gain: " << std::showpoint << wave_gain << std::endl;
		if (force_initial_volume < 0) {
			std::cout << "initial volume: auto" << std::endl;
		}
		std::cout << "center bias level: " << center_bias_level << std::endl;
		std::cout << "slope weight: " << std::showpoint << shifter_weight << std::endl;
		if (start_seconds > 0 || end_seconds >= 0) {
			std::cout << "range: " << start_seconds << "s - ";
			if (end_seconds >= 0) {
				std::cout << end_seconds << "s" << std::endl;
			}
			else {
				std::cout << "end" << std::endl;
			}
		}
		switch (dither_mode) {
			case 0:
				std::cout << "dither: off" << std::endl;
				break;
			case 1:
				std::cout << "dither: Rectangle" << std::endl;
				break;
			case 2:
				std::cout << "dither: Triangle" << std::endl;
				break;
			case 3:
				std::cout << "dither: Highpass Triangle" << std::endl;
				break;
			default:
				break;
		}
		switch (noise_shape_mode) {
			case 0:
				std::cout << "noise shape: off" << std::endl;
				break;
			case 1:
				std::cout << "noise shape: Lowpass" << std::endl;
				break;
			case 2:
				std::cout << "noise shape: Highpass" << std::endl;
				break;
			case 3:
				std::cout << "noise shape: equal-loudness" << std::endl;
				break;
			default:
				break;
		}
		if (use_linearity_correction) {
			std::cout << "linearity correction: on" << std::endl;
		}
		else {
			std::cout << "linearity correction: off" << std::endl;
		}

		std::for_each(in_file_list.cbegin(), in_file_list.cend(), [](std::string in_file_path) {
			processInputFile(in_file_path);
		});
	}
	
	return 0;
}
