#include <stdio.h>
#include <math.h>
#include <iostream>
#include <iomanip>
#include <vector>
#include <algorithm>
#include <boost/multiprecision/cpp_bin_float.hpp>
#include <boost/multiprecision/cpp_int.hpp>

using bigint = boost::multiprecision::cpp_int;
namespace mp = boost::multiprecision;
using f128 = mp::number<mp::cpp_bin_float<128, mp::digit_base_2>>;

static mp::cpp_int comb(int n, int k)
{
	if (k < 0 || k > n) return 0;
	if (k == 0 || k == n) return 1;
	k = (k < n - k) ? k : n - k;
	mp::cpp_int res = 1;
	for (int i = 1; i <= k; ++i)
	{
		res = res * (n - k + i) / i;
	}
	return res;
}

f128 pgauss(int x)
{
	f128 sigma("3.2");
	f128 x2 = f128(x) * f128(x);
	f128 den = f128("2") * sigma * sigma;
	f128 arg = -x2 / den;
	return mp::exp(arg);
}

bigint round_f128_to_bigint(f128 x)
{
	f128 half("0.5");
	f128 y = x + half;
	bigint res = y.convert_to<bigint>();
	return res;
}

// 算法2：构造转移矩阵 K
// pA：源分布；pB：目标分布（现在不再排序，按原始顺序传入）；n：总长度；h：变号点
// 约定：K[h-1][h-1] = 1.0，赤字区最后一行自环，不向外跳转
std::vector<std::vector<f128>> build_K(const std::vector<f128>& pA,
	const std::vector<f128>& pB,
	int n, int h)
{
	std::vector<f128> def(n, f128("0"));
	std::vector<f128> sur(n, f128("0"));
	for (int i = 0; i < h; ++i)
		def[i] = pB[i] - pA[i];
	for (int i = h; i < n; ++i)
		sur[i] = pA[i] - pB[i];

	std::vector<std::vector<f128>> K(n, std::vector<f128>(n, f128("0")));

	// 强制：截断点最后一行自环 K[h-1][h-1] = 1.0
	if (h >= 1)
	{
		K[h - 1][h - 1] = f128("1.0");
	}

	int di = 0;
	int sj = h;

	// di < h-1：避开 h-1，不处理最后一个赤字位置
	while (di < h - 1 && sj < n)
	{
		f128 need = def[di];
		f128 have = sur[sj];
		if (need < f128("0"))
		{
			f128 val = -need / pA[di];
			K[di][di + 1] = val;
			K[di][di] = f128("1.0") - val;
			di++;
		}
		else
		{
			if (need >= have)
			{
				def[di] = need - have;
				f128 val = have / pA[sj];
				K[sj][di] = val;
				K[sj][sj] = f128("1.0") - val;
				sj++;
			}
			else
			{
				def[di] = need - have;
				f128 val = -def[di] / pA[di];
				K[di][di + 1] = val;
				K[di][di] = f128("1.0") - val;
				def[di + 1] = def[di + 1] + def[di];

				f128 val2 = have / pA[sj];
				K[sj][di] = val2;
				K[sj][sj] = f128("1.0") - val2;
				sj++;
				di++;
			}
		}
	}
	return K;
}

int main()
{
	std::cout << std::fixed << std::setprecision(39);
	const int n = 41;
	std::vector<f128> P_6bit_random(n, f128("0"));
	std::vector<f128> P_Gauss(n, f128("0"));

	for (int i = 0; i < n; i++)
	{
		if (i <= 22)
			P_6bit_random[i] = f128("2.0") / f128("64.0");
		else
			P_6bit_random[i] = f128("1.0") / f128("64.0");
	}

	f128 sumA("0");
	for (auto& v : P_6bit_random) sumA += v;
	std::cout << "sum P_6bit_random = " << sumA << "\n";

	// ===== 打印模41分布 =====
	std::cout << "\n===== Mod 41 distribution (i , P_6bit_random[i]) =====\n";
	for (int i = 0; i < n; ++i)
	{
		std::cout << "i = " << std::setw(2) << i
			<< "   P = " << P_6bit_random[i] << "\n";
	}

	for (int i = 0; i < n; i++)
		P_Gauss[i] = pgauss(i);
	P_Gauss[0] = P_Gauss[0] / f128("2");

	f128 sumG("0");
	for (auto& v : P_Gauss) sumG += v;
	for (int i = 0; i < n; i++)
		P_Gauss[i] /= sumG;

	// ===== 打印离散高斯 =====
	std::cout << "\n===== Discrete Gaussian probabilities (i, P_Gauss[i]) =====\n";
	for (int i = 0; i < n; ++i)
	{
		std::cout << "i = " << std::setw(2) << i
			<< "   P = " << P_Gauss[i] << "\n";
	}

	// 不再排序，目标直接取原始顺序 P_Gauss
	const std::vector<f128>& pB = P_Gauss;

	// 打印同下标差值，用来确认 h
	std::cout << "\n===== pB[i] - pA[i] =====\n";
	for (int i = 0; i < n; i++)
	{
		f128 diff = pB[i] - P_6bit_random[i];
		std::cout << i << " diff = " << diff << "\n";
	}

	int h = 7;
	auto K = build_K(P_6bit_random, pB, n, h);

	std::cout << "\n===== K non-diagonal non-zero, scaled by 2^128 =====\n";
	f128 scale("340282366920938463463374607431768211456"); // 2^128
	for (int r = 0; r < n; r++)
	{
		for (int c = 0; c < n; c++)
		{
			if (r == c) continue; // 跳过对角线
			f128 v = K[r][c];
			if (v > f128("1e-30"))
			{
				f128 scaled = v * scale;
				bigint int_val = scaled.convert_to<bigint>();
				std::cout << "K[" << r << "," << c << "] raw = " << v
					<< "  floor( *2^128 ) = " << int_val << "\n";
			}
		}
	}

	std::cout << "\n===== verify pA * K =====" << "\n";
	for (int j = 0; j < n; j++)
	{
		f128 acc("0");
		for (int i = 0; i < n; i++)
		{
			acc += P_6bit_random[i] * K[i][j];
		}
		f128 err = acc - pB[j];
		std::cout << j << "  " << acc << " target " << pB[j]
			<< " err " << err << "\n";
	}

	return 0;
}
