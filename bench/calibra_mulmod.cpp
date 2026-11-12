// calibra_mulmod.cpp — Producto modular con módulo pequeño (fase 10).
//
// Compara, para módulos mónicos de grado n y operandos de grado n - 1, el
// camino de siempre, red.reduce(a * b), con Reducer::mulmod(a, b), que con
// módulos pequeños usa la rutina fusionada (producto y división escolares
// sobre los mismos acumuladores).  Columnas: producto y cuadrado (a·a con el
// mismo objeto).  Sirve para fijar Poly::mulmod_fusionable.
//
// Tal cual, mide la regla en vigor (donde no se fusiona, las dos columnas
// hacen lo mismo y el cociente es 1).  Para ver qué daría la fusión en todos
// los grados hasta 32, compilar con -DALCP_MULMOD_FUSION_MAX=32 (los módulos
// con tabla de reducción de la fase 8, p <= 2^16 y n >= 8 con AVX2, no se
// fusionan nunca).
//
//   g++ -std=c++23 -O3 -Iinclude bench/calibra_mulmod.cpp -lgmpxx -lgmp -static -o build/calibra_mulmod.exe
#include "alcp/alcp.hpp"

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <vector>

using namespace alcp;
using reloj = std::chrono::steady_clock;

template <class Fn>
double mide_ns(Fn fn) {
    double mejor = 1e300;
    for (int tanda = 0; tanda < 5; ++tanda) {
        int veces = 0;
        const auto t0 = reloj::now();
        double dt = 0;
        do {
            for (int i = 0; i < 64; ++i) fn(i);
            veces += 64;
            dt = std::chrono::duration<double, std::nano>(reloj::now() - t0).count();
        } while (dt < 2.0e7);
        mejor = std::min(mejor, dt / veces);
    }
    return mejor;
}

template <class F>
void calibrar(const F& K, const char* nombre) {
    using P = Poly<F>;
    std::printf("\n%s\n%5s %12s %12s %7s %12s %12s %7s\n", nombre, "n", "reduce(a·b)", "mulmod", "x", "reduce(a²)",
                "mulmod", "x");
    for (int n : {2, 3, 4, 6, 7, 8, 12, 16, 24, 32}) {
        const P m = P::random(K, n).monic();
        const typename P::Reducer red(m);
        std::vector<P> as, bs;
        for (int i = 0; i < 16; ++i) {
            as.push_back(P::random(K, n - 1));
            bs.push_back(P::random(K, n - 1));
            if (!(red.reduce(as[i] * bs[i]) == red.mulmod(as[i], bs[i])) ||
                !(red.reduce(as[i] * as[i]) == red.mulmod(as[i], as[i])))
                std::printf("  ¡DISTINTO! n = %d\n", n);
        }
        volatile int s = 0;
        const double t1 = mide_ns([&](int i) { s = s + red.reduce(as[i & 15] * bs[i & 15]).degree(); });
        const double t2 = mide_ns([&](int i) { s = s + red.mulmod(as[i & 15], bs[i & 15]).degree(); });
        const double t3 = mide_ns([&](int i) { s = s + red.reduce(as[i & 15] * as[i & 15]).degree(); });
        const double t4 = mide_ns([&](int i) { s = s + red.mulmod(as[i & 15], as[i & 15]).degree(); });
        std::printf("%5d %12.0f %12.0f %7.2f %12.0f %12.0f %7.2f\n", n, t1, t2, t1 / t2, t3, t4, t3 / t4);
    }
}

int main() {
    set_seed(20261112);
    const BigInt m61 = (BigInt(1) << 61) - 1, m127 = (BigInt(1) << 127) - 1;
    const BigInt p256("52435875175126190479447740508185965837690552500527637822603658699938581184513");
    {
        const Fp64 K(7);
        calibrar(K, "F_7 (Fp64)");
    }
    {
        const Fp64 K(101);
        calibrar(K, "F_101 (Fp64)");
    }
    {
        const Fp64 K(65537);
        calibrar(K, "F_65537 (Fp64)");
    }
    {
        const Fp64 K(1048573);
        calibrar(K, "F_1048573 (Fp64)");
    }
    {
        const Fp64 K(998244353);
        calibrar(K, "F_998244353 (Fp64)");
    }
    {
        const Fp64 K(m61);
        calibrar(K, "F_(2^61-1) (Fp64)");
    }
    {
        const FpN2 K(m127);
        calibrar(K, "F_(2^127-1) (FpN2)");
    }
    {
        const Fp K(p256);
        calibrar(K, "primo de 255 bits (Fp GMP)");
    }
    {
        const FqTab K(BigInt(256));
        calibrar(K, "F_256 (FqTab)");
    }
    {
        const FqTab K(BigInt(7), 4);
        calibrar(K, "F_(7^4) (FqTab)");
    }
    {
        const Fq64 K(Fp64(m61), std::vector<BigInt>{1, 0, 1});
        calibrar(K, "F_((2^61-1)^2) (Fq64)");
    }
    {
        const FqSwar K(BigInt(3), 30);
        calibrar(K, "F_(3^30) (FqSwar)");
    }
    return 0;
}
