// calibra_newton32.cpp — Calibración de los umbrales de la división de Newton
// con las transformadas fijas en el camino AVX2 de 32 bits (fase 16): Fp64 con
// p < 2^30 y NTT.
//
// Se compila DOS veces y se comparan las salidas línea a línea:
//   * forzado: -DALCP_MEDIO_MIN32=8 -DALCP_NEWTON32=8 -DALCP_NEWTON32_AMORT=8
//     (Reducer::reduce y divmod van siempre por la NTT);
//   * nunca:   -DALCP_MEDIO_MIN32=1000000 -DALCP_NEWTON32=1000000 -DALCP_NEWTON32_AMORT=1000000
//     (van por la escolar o, con p <= 2^16, por la tabla del Reducer de la fase 8).
// Para cada cuerpo y cada grado n del divisor (dividendo de grado 2n - 2, el
// caso de los productos de pow_mod) imprime en microsegundos:
//   * reduce: Reducer::reduce con el divisor fijo (la división amortizada);
//   * divmod: Poly::divmod con divisores distintos (la división aislada).
// ENTRADAS VARIADAS (16 dividendos y 16 divisores), mínimo de 5 tandas de
// >= 20 ms, como bench/calibra_newton.cpp.
//
//   g++ -std=c++23 -O3 -Iinclude -D... bench/calibra_newton32.cpp -lgmpxx -lgmp -static -o build/calibra_newton32.exe
#include "alcp/alcp.hpp"

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <vector>

using namespace alcp;
using reloj = std::chrono::steady_clock;
using P = Poly<Fp64>;

template <class Fn>
double medir_us(Fn&& fn) {
    double mejor = 1e300;
    for (int tanda = 0; tanda < 5; ++tanda) {
        int veces = 0;
        auto t0 = reloj::now();
        double dt = 0;
        do {
            fn(veces % 16);
            ++veces;
            dt = std::chrono::duration<double, std::micro>(reloj::now() - t0).count();
        } while (dt < 20000);
        mejor = std::min(mejor, dt / veces);
    }
    return mejor;
}

static P monico(const Fp64& K, int n) {
    std::vector<Fp64::Elem> c(static_cast<std::size_t>(n) + 1);
    for (int i = 0; i < n; ++i) c[static_cast<std::size_t>(i)] = K.random();
    c[static_cast<std::size_t>(n)] = K.one();
    return P(K, std::move(c));
}

static void calibrar(const char* nombre, const char* primo) {
    const Fp64 K{BigInt(primo)};
    (void)(P::random(K, 300) * P::random(K, 300));  // tablas FFT construidas, como dentro de pow_mod
    for (int n : {8, 12, 16, 20, 24, 28, 32, 40, 48, 56, 64, 80, 96, 112, 128, 160, 192, 224, 256, 384, 512}) {
        if (fft::fft_exponent(K, static_cast<std::size_t>(2 * n)) < 0) continue;
        std::vector<P> gs, fs;
        for (int i = 0; i < 16; ++i) {
            gs.push_back(monico(K, n));
            fs.push_back(P::random(K, 2 * n - 2));
        }
        const P::Reducer red(gs[0]);
        for (int i = 0; i < 64; ++i) (void)red.reduce(fs[static_cast<std::size_t>(i % 16)]);  // inverso y tabla ya construidos
        const double tr = medir_us([&](int i) { (void)red.reduce(fs[static_cast<std::size_t>(i)]); });
        const double td = medir_us([&](int i) {
            (void)fs[static_cast<std::size_t>(i)].divmod(gs[static_cast<std::size_t>(i)]);
        });
        std::printf("%s %d %.3f %.3f\n", nombre, n, tr, td);
    }
}

int main() {
    set_seed(20261115);
    calibrar("F_998244353", "998244353");
    calibrar("F_469762049", "469762049");
    calibrar("F_65537", "65537");
    calibrar("F_12289", "12289");
    calibrar("F_7681", "7681");
    return 0;
}
