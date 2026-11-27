//
//  waveform_view.cpp
//  dpcmc-gui
//

#include "waveform_view.h"

#include "implot.h"

#include <algorithm>
#include <cmath>

void plotWaveform(const char *label, const std::vector<double> &samples, double sampleRate,
				  double xMin, double xMax, float pixelWidth, bool stairs, double xOffset)
{
	xMin -= xOffset;
	xMax -= xOffset;
	if (samples.empty() || sampleRate <= 0) {
		// 凡例に表示させるため空のアイテムを登録する
		double dummy = 0;
		ImPlot::PlotLine(label, &dummy, &dummy, 0);
		return;
	}
	const long long count = static_cast<long long>(samples.size());
	long long first = static_cast<long long>(std::floor(xMin * sampleRate)) - 1;
	long long last = static_cast<long long>(std::ceil(xMax * sampleRate)) + 1;
	first = std::max(0LL, first);
	last = std::min(count - 1, last);
	if (last < first) {
		double dummy = 0;
		ImPlot::PlotLine(label, &dummy, &dummy, 0);
		return;
	}
	const long long visible = last - first + 1;
	const int buckets = std::max(1, static_cast<int>(pixelWidth));

	static std::vector<double> xs, ys;
	xs.clear();
	ys.clear();

	if (visible <= buckets * 2) {
		// サンプル単位で描画
		xs.reserve(visible);
		ys.reserve(visible);
		for (long long i=first; i<=last; ++i) {
			xs.push_back(xOffset + i / sampleRate);
			ys.push_back(samples[i]);
		}
		if (stairs) {
			ImPlot::PlotStairs(label, xs.data(), ys.data(), static_cast<int>(xs.size()));
		}
		else {
			ImPlot::PlotLine(label, xs.data(), ys.data(), static_cast<int>(xs.size()));
		}
		return;
	}

	// 1ピクセル当たり最小値と最大値の2点を出力する
	xs.reserve(buckets * 2);
	ys.reserve(buckets * 2);
	const double samplesPerBucket = static_cast<double>(visible) / buckets;
	for (int b=0; b<buckets; ++b) {
		long long s = first + static_cast<long long>(b * samplesPerBucket);
		long long e = first + static_cast<long long>((b + 1) * samplesPerBucket);
		e = std::min(e, last + 1);
		if (e <= s) continue;
		double mn = samples[s], mx = samples[s];
		long long mnPos = s, mxPos = s;
		for (long long i=s+1; i<e; ++i) {
			if (samples[i] < mn) { mn = samples[i]; mnPos = i; }
			if (samples[i] > mx) { mx = samples[i]; mxPos = i; }
		}
		// 時間順に並べて折れ線がつながるようにする
		if (mnPos <= mxPos) {
			xs.push_back(xOffset + mnPos / sampleRate); ys.push_back(mn);
			xs.push_back(xOffset + mxPos / sampleRate); ys.push_back(mx);
		}
		else {
			xs.push_back(xOffset + mxPos / sampleRate); ys.push_back(mx);
			xs.push_back(xOffset + mnPos / sampleRate); ys.push_back(mn);
		}
	}
	ImPlot::PlotLine(label, xs.data(), ys.data(), static_cast<int>(xs.size()));
}
