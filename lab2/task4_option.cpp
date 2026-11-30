#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>

#include <omp.h>

#include "normal_quantile.h"

struct Option {
    double spot = 100.0;       // Цена акции 
    double strike = 100.0;     // Цена покупки по договору
    double rate = 0.05;        // Годовая ставка
    double volatility = 0.2;   // Годовая волатильность
    double maturity = 1.0;     // Срок в годах
};

struct Mcg59 {
    static constexpr std::uint64_t multiplier = 302875106592253ULL; // 13^13
    static constexpr std::uint64_t mask = (std::uint64_t{1} << 59) - 1;
    std::uint64_t state = 123456789123456789ULL;

    explicit Mcg59(std::uint64_t offset) {
        // Переходим сразу к offset-му числу: умножаем seed на 13^(13*offset)
        // по модулю 2^59. Маска оставляет 59 младших битов произведения.
        std::uint64_t factor = multiplier;
        while (offset > 0) {
            if (offset % 2 == 1) {
                state = (state * factor) & mask;
            }
            factor = (factor * factor) & mask;
            offset /= 2;
        }
    }

    double next() {
        // Берём 52 старших бита. Половина шага оставляет число строго внутри (0, 1).
        const double u = (static_cast<double>(state >> 7) + 0.5) * 0x1p-52;
        state = (state * multiplier) & mask;
        return u;
    }
};

struct Sobol1D {
    std::uint64_t index;
    std::uint32_t state = 0;

    explicit Sobol1D(std::uint64_t offset) : index(offset) {
        // В первом измерении число Соболя — это биты кода Грея в обратном порядке.
        std::uint64_t gray = offset ^ (offset >> 1);
        std::uint32_t direction = std::uint32_t{1} << 31;
        while (gray != 0) {
            if (gray % 2 == 1) {
                state ^= direction;
            }
            direction >>= 1;
            gray >>= 1;
        }
    }

    double next() {
        // Половина шага в том числе сдвигает первый ноль внутрь интервала (0, 1).
        const double u = (static_cast<double>(state) + 0.5) * 0x1p-32;
        std::uint64_t bits = ++index;
        std::uint32_t direction = std::uint32_t{1} << 31;
        // При переходе к следующему числу меняется один бит кода Грея.
        while (bits % 2 == 0) {
            direction >>= 1;
            bits >>= 1;
        }
        state ^= direction;
        return u;
    }
};

double normal_cdf(double z) {
    return 0.5 * std::erfc(-z / std::sqrt(2.0));
}

double black_scholes(const Option& option) {
    const double discount = std::exp(-option.rate * option.maturity);
    const double spread = option.volatility * std::sqrt(option.maturity);
    if (spread == 0.0) {
        return std::max(option.spot - option.strike * discount, 0.0);
    }

    const double d1 = (std::log(option.spot) - std::log(option.strike)
                     + option.rate * option.maturity) / spread + 0.5 * spread;
    const double d2 = d1 - spread;
    return option.spot * normal_cdf(d1) - option.strike * discount * normal_cdf(d2);
}

// Общий цикл для двух генераторов. Generator определяет только способ получения u.
template <typename Generator>
double monte_carlo(const Option& option, long long samples, int threads, int& used_threads) {
    const double spread = option.volatility * std::sqrt(option.maturity);
    const double drift = option.rate * option.maturity - 0.5 * spread * spread;
    double sum = 0.0;

    #pragma omp parallel num_threads(threads) reduction(+:sum)
    {
        const int rank = omp_get_thread_num();
        const int team_size = omp_get_num_threads();
        if (rank == 0) {
            used_threads = team_size;
        }

        // Свой диапазон индексов и свой генератор у каждого потока.
        const long long first = samples * rank / team_size;
        const long long end = samples * (rank + 1) / team_size;
        Generator generator(first);
        for (long long i = first; i < end; ++i) {
            const double z = normal_quantile(generator.next());
            const double final_price = option.spot * std::exp(drift + spread * z);
            sum += std::max(final_price - option.strike, 0.0);
        }
    }

    return std::exp(-option.rate * option.maturity) * (sum / samples);
}

int main(int argc, char* argv[]) {
    if (argc != 4 && argc != 9) {
        std::cerr << "Usage: ./task4_option samples threads mcg59|sobol [S0 K r sigma T]\n";
        return 1;
    }

    std::istringstream input(std::string(argv[1]) + ' ' + argv[2]);
    long long samples;
    int threads;
    std::string extra;
    // Генератор Соболя здесь хранит 32 бита на число.
    if (!(input >> samples >> threads) || (input >> extra) || samples <= 0
        || samples > std::numeric_limits<std::uint32_t>::max() || threads <= 0) {
        std::cerr << "Use 1 to 4294967295 samples and a positive thread count.\n";
        return 1;
    }

    const std::string method = argv[3];
    if (method != "mcg59" && method != "sobol") {
        std::cerr << "Choose mcg59 or sobol.\n";
        return 1;
    }

    Option option;
    if (argc == 9) {
        std::stringstream params;
        for (int i = 4; i < argc; ++i) {
            params << argv[i] << ' ';
        }
        if (!(params >> option.spot >> option.strike >> option.rate
                     >> option.volatility >> option.maturity) || (params >> extra)
            || !std::isfinite(option.spot) || !std::isfinite(option.strike)
            || !std::isfinite(option.rate) || !std::isfinite(option.volatility)
            || !std::isfinite(option.maturity) || option.spot <= 0.0 || option.strike <= 0.0
            || option.volatility < 0.0 || option.maturity < 0.0) {
            std::cerr << "Use finite parameters with S0 > 0, K > 0, sigma >= 0 and T >= 0.\n";
            return 1;
        }
    }

    omp_set_dynamic(0);
    const double reference = black_scholes(option);
    int used_threads = 0;
    const double start_time = omp_get_wtime();
    const double estimate = method == "mcg59"
        ? monte_carlo<Mcg59>(option, samples, threads, used_threads)
        : monte_carlo<Sobol1D>(option, samples, threads, used_threads);
    const double seconds = omp_get_wtime() - start_time;
    if (!std::isfinite(estimate) || !std::isfinite(reference)) {
        std::cerr << "Option result is outside the numeric range.\n";
        return 1;
    }

    std::cout << "samples,threads,method,estimate,reference,error,seconds\n"
              << std::setprecision(15) << samples << ',' << used_threads << ',' << method
              << ',' << estimate << ',' << reference << ',' << std::abs(estimate - reference)
              << ',' << seconds << '\n';
}
