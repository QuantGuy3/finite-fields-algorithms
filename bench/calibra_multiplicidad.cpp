// calibra_multiplicidad.cpp — Multiplicidades de factor() a partir del
// cofactor (fase 13).
//
// Mide factor() frente a una copia del flujo anterior (radical, DDF, EDF y la
// multiplicidad de cada factor dividiendo f entero), con la misma semilla en
// las dos y alternándolas dentro del mismo proceso.  Da el mínimo de 7 tandas
// y el cociente anterior / nuevo.
//
// Formas de entrada: libre de cuadrados (la multiplicidad no divide nada), la
// forma de los escenarios `factor` de la suite (algunos factores al cuadrado) y
// una con multiplicidades altas.
//
//   g++ -std=c++23 -O3 -Iinclude -Wa,-mbig-obj bench/calibra_multiplicidad.cpp -lgmpxx -lgmp -static -o build/calibra_multiplicidad.exe
#include "alcp/alcp.hpp"

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <vector>

using namespace alcp;
using reloj = std::chrono::steady_clock;

template <class F>
auto factor_anterior(const Poly<F>& f) {
    using P = Poly<F>;
    typename P::Factorization R;
    R.leading = f.lead();
    if (f.degree() == 0) return R;
    const P g = f.radical();
    std::vector<P> irreducibles;
    for (auto& [d, prod] : g.distinct_degree()) {
        auto part = prod.equal_degree(d);
        irreducibles.insert(irreducibles.end(), part.begin(), part.end());
    }
    for (auto& u : irreducibles) R.factors.emplace_back(u, f.multiplicity(u));
    std::sort(R.factors.begin(), R.factors.end(),
              [](const std::pair<P, int>& a, const std::pair<P, int>& b) { return P::canonical_less(a.first, b.first); });
    return R;
}

template <class Fn>
double medir_us(Fn&& fn) {
    int veces = 0;
    const auto t0 = reloj::now();
    double dt = 0;
    do {
        fn(veces % 8);
        ++veces;
        dt = std::chrono::duration<double, std::micro>(reloj::now() - t0).count();
    } while (dt < 30000 || veces < 8);
    return dt / veces;
}

// forma: pares (grado, multiplicidad) de factores mónicos aleatorios.
template <class F>
void medir(const F& K, const std::vector<std::pair<int, int>>& forma, const char* nombre, const char* que) {
    using P = Poly<F>;
    std::vector<P> fs;
    for (int i = 0; i < 8; ++i) {
        P f = P::one(K);
        for (auto [d, m] : forma) {
            const P u = P::random(K, d).monic();
            for (int j = 0; j < m; ++j) f = f * u;
        }
        fs.push_back(f);
        set_seed(50 + i);
        const auto a = factor_anterior(f);
        set_seed(50 + i);
        const auto b = f.factor();
        bool ok = a.factors.size() == b.factors.size();
        for (std::size_t k = 0; ok && k < a.factors.size(); ++k) ok = a.factors[k].first == b.factors[k].first && a.factors[k].second == b.factors[k].second;
        if (!ok) std::printf("  ¡FACTORIZACIÓN DISTINTA!\n");
    }
    double ant = 1e300, nue = 1e300;
    for (int tanda = 0; tanda < 7; ++tanda) {
        ant = std::min(ant, medir_us([&](int i) {
            set_seed(50 + i);
            (void)factor_anterior(fs[static_cast<std::size_t>(i)]);
        }));
        nue = std::min(nue, medir_us([&](int i) {
            set_seed(50 + i);
            (void)fs[static_cast<std::size_t>(i)].factor();
        }));
    }
    std::printf("%-22s %-22s grado %3d   anterior %9.1f us   nuevo %9.1f us   %5.2fx\n", nombre, que, fs[0].degree(), ant, nue, ant / nue);
    std::fflush(stdout);
}

template <class F>
void cuerpo(const F& K, const char* nombre, const std::vector<std::pair<int, int>>& suite, int escala) {
    std::vector<std::pair<int, int>> libre, alta;
    for (auto [d, m] : suite) libre.emplace_back(d, 1);
    alta = {{1, 4}, {2, 3}, {3, 2}, {escala, 1}};
    medir(K, libre, nombre, "libre de cuadrados");
    medir(K, suite, nombre, "forma de la suite");
    medir(K, alta, nombre, "multiplicidades altas");
}

int main() {
    set_seed(20261115);
    const BigInt m61 = (BigInt(1) << 61) - 1, m127 = (BigInt(1) << 127) - 1;
    const BigInt p256("52435875175126190479447740508185965837690552500527637822603658699938581184513");
    // Las formas son las de bench/bench_suite.cpp para el escenario factor de cada grupo.
    cuerpo(Fp64(BigInt(7)), "F_7", {{1, 2}, {2, 1}, {3, 2}, {5, 1}, {8, 1}, {12, 1}, {13, 1}, {14, 1}}, 20);
    cuerpo(Fp64(BigInt(101)), "F_101", {{1, 3}, {2, 2}, {4, 1}, {6, 1}, {9, 1}, {14, 1}, {20, 1}, {40, 1}}, 40);
    cuerpo(Fp64(BigInt(998244353)), "F_998244353", {{1, 2}, {2, 1}, {3, 1}, {5, 2}, {8, 1}, {15, 1}}, 20);
    cuerpo(Fp64(m61), "F_(2^61-1)", {{1, 2}, {2, 1}, {4, 1}, {6, 1}, {12, 1}}, 12);
    cuerpo(FpN2(m127), "F_(2^127-1)", {{1, 2}, {2, 1}, {3, 1}, {5, 1}, {7, 1}}, 8);
    cuerpo(FpN4(p256), "255 bits (FpN<4>)", {{1, 2}, {2, 1}, {3, 1}, {5, 1}}, 5);
    cuerpo(FqTab(BigInt(256)), "F_256", {{1, 2}, {2, 1}, {3, 2}, {5, 1}, {8, 1}, {7, 1}}, 12);
    cuerpo(FqTab(BigInt(7), 4), "F_(7^4)", {{1, 2}, {2, 1}, {3, 1}, {5, 1}, {8, 1}}, 10);
    cuerpo(Fq64(Fp64(m61), std::vector<BigInt>{1, 0, 1}), "F_((2^61-1)^2)", {{1, 2}, {2, 1}, {3, 1}}, 4);
    cuerpo(FqSwar(BigInt(3), 30), "F_(3^30)", {{1, 2}, {3, 1}}, 3);
    return 0;
}
