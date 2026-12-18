// The program of docs/sphinx/roots/find-a-bracket.md: search for a bracket from a guess, then solve in it. The
// page shows the parts between the markers and the output in the raw strings; main returns non-zero unless the
// program prints that output and what the page says holds. The count and the bracket are the independent
// prototype's (.scratch/roots5/proto5d.py, as in tests/test_roots_search.cpp), for fn written as here and builds
// without FMA contraction.

// clang-format off
// <includes>
#include <numerixx/roots.hpp>

#include <print>

namespace rt = nxx::roots;
// </includes>
// clang-format on

#include "printed.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <string>
#include <vector>

namespace {

    constexpr auto wallis_fn = [](double x) { return (x * x - 2.0) * x - 5.0; };

    // search takes T from its guess, so search(fn, 0) asks for an int and fails the constraint real<T>.
    template<typename G>
    constexpr bool searchable = requires(G const &guess) { nxx::roots::search(wallis_fn, guess); };
    static_assert(searchable<double> && !searchable<int>);

} // namespace

int main(int /*argc*/, char **argv)
{
    if (!docs::capture(argv)) return 100;
    // clang-format off
    // <search>
    auto const wallis = [](double x) { return (x * x - 2.0) * x - 5.0; };
    auto const bracket = rt::search(wallis, 0.0);
    if (bracket) std::println("[{}, {}]", bracket->lower, bracket->upper);
    // </search>

    // <chain>
    auto const root = rt::search(wallis, 0.0).and_then([&](rt::Bracket<double> const &b) {
        return rt::solve<rt::Brent>(wallis, b);
    });
    if (root) std::println("{:.17g} +- {:.1e}", root->value, root->abs_error);
    else std::println("no root: {}", root.error());
    // </chain>
    // clang-format on

    constexpr std::string_view search_output = R"(
[1.7299511718750002, 2.5949267578125004]
)";
    constexpr std::string_view chain_output = R"(
2.0945514815423265 +- 8.9e-16
)";
    if (!(docs::printed() == std::string(docs::quoted(search_output)) + std::string(docs::quoted(chain_output))))
        return 6;

    if (!bracket || !root) return 1;

    // The prototype's bracket and its 27 evaluations.
    int calls = 0;
    auto const counted = rt::search(
        [&](double x) {
            ++calls;
            return wallis(x);
        },
        0.0);
    if (!(counted == rt::Bracket{ .lower = 0x1.bade147ae147cp+0, .upper = 0x1.4c268f5c28f5dp+1 } && calls == 27))
        return 2;
    if (!(*bracket == *counted)) return 3;

    // The root 2.0945514815423265915 (mpmath): within abs_error + c, c = 2e-16 for fn's rounding (x * x, - 2, * x and
    // - 5 near the root, over |f'| = 11.2), plus half an ulp of the root for the reference in a double, 2.3e-16.
    double const reference = 2.0945514815423265915;
    double const eps = std::numeric_limits<double>::epsilon();
    if (!(std::abs(root->value - reference) <= root->abs_error + 2e-16 + 2.3e-16)) return 4;
    if (!(root->abs_error <= 2 * (std::numeric_limits<double>::denorm_min() + 2 * eps * root->value))) return 5;

    // "From a guess of 300 the search tries 294 and 306, then 291 and 309, then 286.5 and 313.5": the steps
    // 300 / 50 = 6 and 6 (3/2)^k, each point exact in a double. A function positive everywhere, so that the search goes
    // on.
    std::vector<double> tried;
    auto const positive = [&tried](double x) {
        tried.push_back(x);
        return 1.0;
    };
    (void)rt::search(positive, 300.0);
    std::vector<double> const first{300.0, 294.0, 306.0, 291.0, 309.0, 286.5, 313.5};
    if (!(tried.size() > first.size() && std::equal(first.begin(), first.end(), tried.begin()))) return 7;

    // "0.02 away from a guess of 0": the header's first step is 1/50 at x0 = 0, so the second and third points the
    // search evaluates are -1/50 and 1/50, each the double nearest 0.02 or its negation (a correctly rounded quotient,
    // as the literal is). The bracket check above pins the later steps too, through 0.02 (3/2)^k.
    std::vector<double> from_zero;
    (void)rt::search(
        [&from_zero](double x) {
            from_zero.push_back(x);
            return 1.0;
        },
        0.0);
    if (!(from_zero.size() > 3 && from_zero[0] == 0.0 && from_zero[1] == -0.02 && from_zero[2] == 0.02)) return 8;
    return 0;
}
