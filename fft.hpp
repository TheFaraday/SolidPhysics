#pragma once
#include <vector>
#include <complex>
#include <cmath>
#include <algorithm>

using Complex = std::complex<double>;
inline constexpr double PI = std::acos(-1.0);

void BitReverse(std::vector<Complex>& InArr);
std::vector<Complex> FFT(std::vector<Complex> InArr);
