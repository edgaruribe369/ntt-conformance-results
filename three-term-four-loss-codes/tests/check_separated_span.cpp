// Copyright (c) 2027 Edgar Uribe
// SPDX-License-Identifier: MIT
#include <array>
#include <cstdint>
#include <iostream>
#include <set>

using Nodes = std::array<int, 9>;

bool collinear(const Nodes& nodes) {
    std::array<std::int64_t, 3> sums{}, pair_sums{}, products{};
    for (int i = 0; i < 3; ++i) {
        const std::int64_t a = nodes[i], b = nodes[i + 3], c = nodes[i + 6];
        sums[i] = a + b + c;
        pair_sums[i] = a*b + a*c + b*c;
        products[i] = a*b*c;
    }
    return (pair_sums[1] - pair_sums[0]) * (sums[2] - sums[0])
               == (sums[1] - sums[0]) * (pair_sums[2] - pair_sums[0])
        && (products[1] - products[0]) * (sums[2] - sums[0])
               == (sums[1] - sums[0]) * (products[2] - products[0]);
}

void enumerate(int position, int width, Nodes& nodes, std::set<Nodes>& found) {
    if (position == 8) {
        nodes[8] = width;
        if (collinear(nodes)) {
            found.insert(nodes);
        }
        return;
    }
    for (int n = nodes[position - 1] + 5; n <= width - 5*(8-position); ++n) {
        nodes[position] = n;
        enumerate(position + 1, width, nodes, found);
    }
}

int main() {
    const std::set<Nodes> expected = {
        {0,16,21,29,35,40,46,51,68},
        {0,17,22,28,33,39,47,52,68},
    };
    for (int width = 40; width <= 68; ++width) {
        Nodes nodes{};
        std::set<Nodes> found;
        enumerate(1, width, nodes, found);
        if ((width < 68 && !found.empty()) || (width == 68 && found != expected)) {
            std::cerr << "Unexpected support count at width " << width << '\n';
            return 1;
        }
    }
    std::cout << "Widths 40-67 excluded; two reflected candidates at width 68.\n";
}
