#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <random>
#include <sstream>
#include <string>

#include <omp.h>

int main(int argc, char* argv[]) {
    if (argc != 3) {
        std::cerr << "Usage: ./task1_pi samples threads\n";
        return 1;
    }

    std::istringstream input(std::string(argv[1]) + ' ' + argv[2]);
    long long samples;
    int threads;
    std::string extra;
    if (!(input >> samples >> threads) || (input >> extra) || samples <= 0 || threads <= 0) {
        std::cerr << "Samples and threads must be positive integers.\n";
        return 1;
    }

    constexpr long long block_size = 16384;
    const long long blocks = 1 + (samples - 1) / block_size;
    long long hits = 0;
    int used_threads = 0;
    omp_set_dynamic(0);

    const double start_time = omp_get_wtime();
    #pragma omp parallel num_threads(threads) reduction(+:hits)
    {
        #pragma omp single nowait
        { used_threads = omp_get_num_threads(); }

        #pragma omp for schedule(static)
        for (long long block = 0; block < blocks; ++block) {
            std::mt19937 generator(1234567u + static_cast<std::uint32_t>(block));
            std::uniform_real_distribution<double> coordinate(-1.0, 1.0);
            const long long count = std::min(block_size, samples - block * block_size);

            for (long long i = 0; i < count; ++i) {
                const double x = coordinate(generator);
                const double y = coordinate(generator);
                if (x * x + y * y <= 1.0) {
                    ++hits;
                }
            }
        }
    }
    const double seconds = omp_get_wtime() - start_time;

    const double estimate = 4.0 * hits / samples;
    const double error = std::abs(estimate - std::acos(-1.0));
    std::cout << "samples,threads,hits,estimate,error,seconds\n"
              << std::setprecision(15) << samples << ',' << used_threads << ',' << hits
              << ',' << estimate << ',' << error << ',' << seconds << '\n';
}
