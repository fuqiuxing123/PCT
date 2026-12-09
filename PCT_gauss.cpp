#include <iostream>
#include <cstdint>
#include <random>
#include <vector>
#include <algorithm>
#include <boost/multiprecision/cpp_int.hpp>
#include <boost/multiprecision/cpp_bin_float.hpp>

using bigint = boost::multiprecision::cpp_int;
namespace mp = boost::multiprecision;
using f128 = mp::number<mp::cpp_bin_float<128, mp::digit_base_2>>;

const int GAUSS_MIN = -40;
const int GAUSS_MAX = 40;
const int GAUSS_RANGE = GAUSS_MAX - GAUSS_MIN + 1;

std::vector<f128> gauss_pdf;
std::vector<f128> gauss_cdf;
std::vector<int>  gauss_support;

f128 pgauss(int x)
{
	f128 sigma("3.2");
	f128 x2 = f128(x) * f128(x);
	f128 den = f128("2") * sigma * sigma;
	f128 arg = -x2 / den;
	return mp::exp(arg);
}

void build_gauss_table()
{
	gauss_pdf.resize(GAUSS_RANGE);
	gauss_cdf.resize(GAUSS_RANGE);
	gauss_support.resize(GAUSS_RANGE);

	f128 S("0");
	for (int i = 0; i < GAUSS_RANGE; ++i)
	{
		int x = GAUSS_MIN + i;
		gauss_support[i] = x;
		gauss_pdf[i] = pgauss(x);
		S += gauss_pdf[i];
	}

	f128 acc("0");
	for (int i = 0; i < GAUSS_RANGE; ++i)
	{
		gauss_pdf[i] /= S;
		acc += gauss_pdf[i];
		gauss_cdf[i] = acc;
	}
}

int sample_gauss(const f128 &u)
{
	int lo = 0, hi = GAUSS_RANGE - 1;
	while (lo < hi)
	{
		int mid = (lo + hi) / 2;
		if (u <= gauss_cdf[mid])
			hi = mid;
		else
			lo = mid + 1;
	}
	return gauss_support[lo];
}

int main()
{
	const int N = 41;
	const long long SAMPLE_CNT = 1000000;

	long long count_cct[83] = { 0 };
	long long count_gauss[81] = { 0 };

	build_gauss_table();

	bigint tab128[N] = {
		bigint("236774665924177824114436996352205186629"),
		bigint("29722388068880364090086273255277836745"),
		bigint("8209514822031446248875218410849075864"),
		bigint("130208179574152925363079860652434293339"),
		bigint("78151201955018101338140427890645055618"),
		bigint("127852768078726580279195798090974086386"),
		bigint("0"),
		bigint("92142794658855681189608547138821493049"),
		bigint("220990935319879347454855561889588111740"),
		bigint("288269486972003214911286705261763325926"),
		bigint("319713944567673309943965671407642992652"),
		bigint("332905371883190128777255974980475672099"),
		bigint("337882725053696508968702593609578051367"),
		bigint("339574418203397342318123730175669270615"),
		bigint("340092938299968950311727130468808533721"),
		bigint("340236396569340139914506675942640184702"),
		bigint("340272248832230036745956691216779708369"),
		bigint("340280347124651643220532161489140019322"),
		bigint("340282001237673592955733368646227122555"),
		bigint("340282306873977596624412665825006437905"),
		bigint("340282357978305487053359790022681614577"),
		bigint("340282365713046166734271399762720717667"),
		bigint("340282366772966496830066812782235688961"),
		bigint("340282366888057153940167820019963237543"),
		bigint("340282366917625038052081199345964446706"),
		bigint("340282366920635637071944347488547842048"),
		bigint("340282366920913362021223034260109707455"),
		bigint("340282366920936576375798153036800546987"),
		bigint("340282366920938334794392060095200837832"),
		bigint("340282366920938455506470804498434535581"),
		bigint("340282366920938463017099382171805566650"),
		bigint("340282366920938463440673351878159393697"),
		bigint("340282366920938463462327272938487306256"),
		bigint("340282366920938463463330783699087185058"),
		bigint("340282366920938463463372944318784376293"),
		bigint("340282366920938463463374550188743743652"),
		bigint("340282366920938463463374605644820604677"),
		bigint("340282366920938463463374607381175320543"),
		bigint("340282366920938463463374607430469072510"),
		bigint("340282366920938463463374607431737955552"),
		bigint("340282366920938463463374607431767572379")
	};


	uint8_t tab6idx[N] = {
		1, 2, 3, 4, 5, 6,
		0, 0, 0, 0, 0, 0,
		1, 1, 1, 1, 1, 1,
		2, 2, 2, 2, 2, 2,
		3, 3, 3, 3, 3, 3,
		3, 3, 3, 4, 4, 4,
		4, 4, 5, 5, 5
	};
	std::random_device rd;
	std::mt19937_64 gen(rd());
	std::uniform_int_distribution<uint64_t> dist_u64;

	for (long long s = 0; s < SAMPLE_CNT; ++s)
	{
		// CCT 采样不变
		uint8_t r1bit = static_cast<uint8_t>(dist_u64(gen) & 1);
		uint8_t r6bit = static_cast<uint8_t>(dist_u64(gen) & 0x3F);
		uint64_t lo = dist_u64(gen);
		uint64_t hi = dist_u64(gen);
		bigint r128bit = (bigint(hi) << 64) | lo;

		int idx = (r6bit & 0x3F) % 41;
		bigint v_ref = tab128[idx];
		int alt_idx = tab6idx[idx];
		int out_idx = (r128bit > v_ref) ? idx : alt_idx;
		int val_cct = (r1bit == 0) ? out_idx : -out_idx;
		count_cct[val_cct + 41]++;

		// 生成 [0,1) f128
		uint64_t r = dist_u64(gen);
		f128 u(r);
		u /= f128("18446744073709551616");
		int val_g = sample_gauss(u);
		count_gauss[val_g + 40]++;
	}

	std::cout << "x\tCCT\tGaussian\n";
	for (int x = -40; x <= 40; ++x)
	{
		long long cct = count_cct[x + 41];
		long long g = count_gauss[x + 40];
		std::cout << x << "\t" << cct << "\t" << g << "\n";
	}

	return 0;
}
