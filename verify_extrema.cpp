// Exact coefficient ranges for zero-diagonal upper Hessenberg matrices.
// Entries immediately below the main diagonal are 1; entries above it are 0,1,2.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>

namespace {
constexpr int max_order = 8;
using Number = std::int64_t;
using Polynomial = std::array<Number, max_order + 1>;
using Columns = std::array<unsigned, max_order + 1>;

struct Extremum {
    Number value;
    std::uint64_t multiplicity = 0;  // In the population {0,2}.
    Columns witness{};
};

struct Range {
    Extremum minimum{std::numeric_limits<Number>::max()};
    Extremum maximum{std::numeric_limits<Number>::min()};
};

class Certificate {
    std::array<Polynomial, max_order + 1> leading{};
    std::array<std::array<Range, max_order + 1>, max_order + 1> ranges{};
    std::array<std::uint64_t, max_order + 1> prefixes{};
    Columns columns{};

    static void update(Extremum& record, Number candidate, bool is_better,
                       std::uint64_t ways, const Columns& witness) {
        if (is_better) {
            record = {candidate, ways, witness};
        } else if (candidate == record.value) {
            record.multiplicity += ways;
        }
    }

    void score_last_column(int n) {
        ++prefixes[n];
        for (int k = 0; k <= n; ++k) {
            const Number shifted = k == 0 ? 0 : leading[n - 1][k - 1];
            Number lower = shifted, upper = shifted;
            unsigned lower_mask = 0, upper_mask = 0;
            int free_entries = 0;

            // [x^k]P_n = [x^{k-1}]P_{n-1} - sum_i h_{i+1,n} [x^k]P_i.
            // Choose the endpoints independently according to each coefficient's sign.
            for (int i = 0; i < n - 1; ++i) {
                const Number change = -2 * leading[i][k];
                if (change < 0) {
                    lower += change;
                    lower_mask |= 1U << i;
                } else if (change > 0) {
                    upper += change;
                    upper_mask |= 1U << i;
                } else {
                    ++free_entries;
                }
            }
            const std::uint64_t ways = std::uint64_t{1} << free_entries;
            Range& range = ranges[n][k];
            columns[n] = lower_mask;
            update(range.minimum, lower, lower < range.minimum.value, ways, columns);
            columns[n] = upper_mask;
            update(range.maximum, upper, upper > range.maximum.value, ways, columns);
        }
    }

    void visit(int n) {
        score_last_column(n);
        if (n == max_order) return;

        // Retain the chosen last column only when constructing a larger prefix.
        const unsigned choices = 1U << (n - 1);
        for (unsigned mask = 0; mask < choices; ++mask) {
            columns[n] = mask;
            Polynomial next{};
            for (int k = 0; k < n; ++k) next[k + 1] = leading[n - 1][k];
            for (int i = 0; i < n - 1; ++i) {
                if ((mask & (1U << i)) == 0) continue;
                for (int k = 0; k <= i; ++k) next[k] -= 2 * leading[i][k];
            }
            leading[n] = next;
            visit(n + 1);
        }
    }

    void check_extremal_face() const {
        // This vertex has the five free entries equal to zero. A set bit i-1
        // in the mask for column j means H(i,j)=2 (one-based matrix indices).
        const Columns fixed = {0, 0, 1, 3, 6, 12, 24, 49, 98};
        constexpr int free_rows[] = {1, 3, 2, 1, 3};
        constexpr int free_cols[] = {6, 6, 7, 8, 8};
        const auto& coefficient = ranges[8][1];
        if (coefficient.minimum.value != -100 || coefficient.minimum.multiplicity != 32
                || coefficient.maximum.value >= 100) std::abort();
        for (int k = 0; k <= 8; ++k) {
            if (k != 1 && (ranges[8][k].minimum.value <= -100
                    || ranges[8][k].maximum.value >= 100)) std::abort();
        }

        for (unsigned vertex = 0; vertex < 32; ++vertex) {
            Columns masks = fixed;
            for (int t = 0; t < 5; ++t) {
                const unsigned bit = 1U << (free_rows[t] - 1);
                if (fixed[free_cols[t]] & bit) std::abort();
                if ((vertex >> t) & 1U) masks[free_cols[t]] |= bit;
            }
            // Only the constant and linear terms are needed here.
            std::array<Number, 9> constant{}, linear{};
            constant[0] = 1;
            for (int j = 1; j <= 8; ++j) {
                linear[j] = constant[j - 1];
                for (int i = 0; i < j - 1; ++i) {
                    if ((masks[j] >> i) & 1U) {
                        constant[j] -= 2 * constant[i];
                        linear[j] -= 2 * linear[i];
                    }
                }
            }
            if (linear[8] != -100) std::abort();
        }
        // All 32 maximizing binary corners are accounted for by this face.
        // A ternary point is a convex average of its supporting vertices,
        // so exactly the 3^5 ternary points on the face can attain height 100.
        std::cout << "\nn=8 maximizers: 32 binary corners of one five-dimensional face; "
                     "243 ternary matrices.\n";
    }

public:
    void run() {
        leading[0][0] = 1;
        visit(1);
        std::cout << "n,k,min,max,min_corner_count,max_corner_count\n";
        for (int n = 1; n <= max_order; ++n) {
            const auto expected = std::uint64_t{1} << ((n - 1) * (n - 2) / 2);
            if (prefixes[n] != expected) std::abort();
            for (int k = 0; k <= n; ++k) {
                const Range& r = ranges[n][k];
                std::cout << n << ',' << k << ',' << r.minimum.value << ',' << r.maximum.value
                          << ',' << r.minimum.multiplicity << ',' << r.maximum.multiplicity << '\n';
            }
        }

        std::cout << "\nn,height,k,coefficient,prefixes,column_masks (beginning with column 1)\n";
        for (int n = 1; n <= max_order; ++n) {
            Number height = -1;
            int degree = 0;
            Extremum best{};
            for (int k = 0; k <= n; ++k) {
                const Range& r = ranges[n][k];
                for (const Extremum* ex : {&r.minimum, &r.maximum}) {
                    if (std::abs(ex->value) > height) {
                        height = std::abs(ex->value);
                        degree = k;
                        best = *ex;
                    }
                }
            }
            std::cout << n << ',' << height << ',' << degree << ',' << best.value << ','
                      << prefixes[n] << ',';
            for (int j = 1; j <= n; ++j) std::cout << (j == 1 ? "" : " ") << best.witness[j];
            std::cout << '\n';
        }
        check_extremal_face();
    }
};
}

int main() {
    Certificate certificate;
    certificate.run();
}
