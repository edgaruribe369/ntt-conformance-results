// Copyright (c) 2026 Edgar Uribe
// SPDX-License-Identifier: MIT
// Reads certified integer root coordinates from all_mask_certificate.py.

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <numeric>

constexpr int dimension = 27;
constexpr int size = 9;
constexpr std::int64_t scale = 10'000'000;
constexpr std::int64_t error = 2 * size;
using Coordinates = std::array<std::int64_t, dimension>;

std::array<Coordinates, dimension> roots_re;
std::array<Coordinates, dimension> roots_im;
std::int64_t minimum_sum = std::numeric_limits<std::int64_t>::max();
int visited = 0;

std::int64_t lower_coordinate(std::int64_t value) {
    return std::max({std::int64_t{0}, value - error, -value - error});
}

void visit_masks(int start, int remaining, Coordinates& real, Coordinates& imag) {
    if (remaining == 0) {
        Coordinates squared;
        for (int t = 0; t < dimension; ++t) {
            const auto x = lower_coordinate(real[t]);
            const auto y = lower_coordinate(imag[t]);
            squared[t] = x*x + y*y;
        }
        std::nth_element(squared.begin(), squared.begin() + size, squared.end());
        const auto sum = std::accumulate(
            squared.begin(), squared.begin() + size, std::int64_t{0}
        );
        minimum_sum = std::min(minimum_sum, sum);
        ++visited;
        return;
    }

    for (int label = start; label <= dimension - remaining; ++label) {
        for (int t = 0; t < dimension; ++t) {
            real[t] += roots_re[label][t];
            imag[t] += roots_im[label][t];
        }
        visit_masks(label + 1, remaining - 1, real, imag);
        for (int t = 0; t < dimension; ++t) {
            real[t] -= roots_re[label][t];
            imag[t] -= roots_im[label][t];
        }
    }
}

int main() {
    Coordinates real_unit, imag_unit;
    for (int i = 0; i < dimension; ++i) {
        if (!(std::cin >> real_unit[i] >> imag_unit[i])) {
            return 1;
        }
        if (std::abs(real_unit[i]) > scale || std::abs(imag_unit[i]) > scale) {
            return 1;
        }
    }
    for (int label = 0; label < dimension; ++label) {
        for (int t = 0; t < dimension; ++t) {
            const auto difference = label - t;
            const auto exponent = (dimension - 7*difference*difference % dimension) % dimension;
            roots_re[label][t] = real_unit[exponent];
            roots_im[label][t] = imag_unit[exponent];
        }
    }

    auto real = roots_re[0];
    auto imag = roots_im[0];
    for (auto& value : imag) {
        value += 3 * scale;
    }
    visit_masks(1, size - 1, real, imag);
    std::cout << visited << ' ' << minimum_sum << '\n';
}
