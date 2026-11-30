#pragma once

#include <cmath>

// Преобразует равномерное u из (0, 1) в значение стандартного нормального
// распределения. Рациональное приближение Питера Аклама.
inline double normal_quantile(double u) {
    constexpr double tail = 0.02425;
    if (u < tail || u > 1.0 - tail) {
        const bool lower = u < tail;
        const double q = std::sqrt(-2.0 * std::log(lower ? u : 1.0 - u));
        const double numerator = (((((-0.007784894002430293 * q - 0.3223964580411365) * q
            - 2.400758277161838) * q - 2.549732539343734) * q + 4.374664141464968) * q
            + 2.938163982698783);
        const double denominator = ((((0.007784695709041462 * q + 0.3224671290700398) * q
            + 2.445134137142996) * q + 3.754408661907416) * q + 1.0);
        return lower ? numerator / denominator : -numerator / denominator;
    }

    const double q = u - 0.5;
    const double r = q * q;
    const double numerator = (((((-39.69683028665376 * r + 220.9460984245205) * r
        - 275.9285104469687) * r + 138.3577518672690) * r - 30.66479806614716) * r
        + 2.506628277459239) * q;
    const double denominator = (((((-54.47609879822406 * r + 161.5858368580409) * r
        - 155.6989798598866) * r + 66.80131188771972) * r - 13.28068155288572) * r + 1.0);
    return numerator / denominator;
}
