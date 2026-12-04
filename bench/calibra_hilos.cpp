// calibra_hilos.cpp — Calibración de kParWordMin y kParWord32Min (fase 16): a
// partir de qué tamaño de transformada compensa lanzar la segunda transformada
// directa del producto NTT de Fp64 en otro hilo.
//
// Se compila con -DALCP_PAR_WORD_MIN=4096 (los hilos se usan en todos los
// tamaños medidos) y se ejecuta DOS veces: tal cual y con ALCP_THREADS=1.  El
// cociente de las dos salidas, línea a línea, es lo que ganan (o pierden) los
// hilos en cada tamaño.  Dos cuerpos: F_998244353 (camino AVX2 de 32 bits) y
// F_(29·2^57 + 1) (radix 4 escalar).  Producto de dos polinomios de grado
// n/2 - 1 (transformada de tamaño n exacto), mínimo de 9 repeticiones.
//
//   g++ -std=c++23 -O3 -DALCP_PAR_WORD_MIN=4096 -Iinclude bench/calibra_hilos.cpp -lgmpxx -lgmp -static -o build/calibra_hilos.exe
//   build/calibra_hilos.exe > con_hilos.txt
//   ALCP_THREADS=1 build/calibra_hilos.exe > un_hilo.txt
#include "alcp/fp64.hpp"
#include "alcp/polynomial.hpp"

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <vector>

using namespace alcp;
using P = Poly<Fp64>;

static double ahora() {
    using namespace std::chrono;
    return duration<double>(steady_clock::now().time_since_epoch()).count();
}

static void caso(const char* nombre, const char* pstr) {
    Fp64 K{BigInt(pstr)};
    for (unsigned k = 12; k <= 20; ++k) {
        const std::size_t n = std::size_t(1) << k;
        const int d = static_cast<int>(n / 2 - 1);  // L = n - 1: transformada de tamaño n exacto
        P a = P::random(K, d), b = P::random(K, d), r(K);
        (void)(a * b);
        const int it = std::max(1, static_cast<int>((std::size_t(1) << 21) / n));
        double mejor = 1e300;
        for (int rep = 0; rep < 9; ++rep) {
            const double t0 = ahora();
            for (int i = 0; i < it; ++i) r = a * b;
            mejor = std::min(mejor, (ahora() - t0) / it);
        }
        std::printf("%s n=2^%u %.2f\n", nombre, k, mejor * 1e6);
    }
}

int main() {
    set_seed(5);
    std::printf("hilos=%u\n", par::max_threads());
    caso("avx2", "998244353");
    caso("r4", "4179340454199820289");
    return 0;
}
