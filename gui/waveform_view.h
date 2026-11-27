//
//  waveform_view.h
//  dpcmc-gui
//
//  ImPlotでの波形描画 (表示範囲に応じて最小値/最大値で間引く)
//

#pragma once

#include <vector>

// samples を表示範囲 [xMin, xMax] (秒) 内だけ、pixelWidth に合わせて間引いて描画する
// stairs が true の場合、間引かない表示では階段状に描画する
// xOffset は先頭サンプルの表示位置 (秒)
void plotWaveform(const char *label, const std::vector<double> &samples, double sampleRate,
				  double xMin, double xMax, float pixelWidth, bool stairs, double xOffset = 0);
