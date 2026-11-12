// calibra_sininv.cpp — Euclides clásico con y sin inversión por paso (fase 9).
//
// Mide el bucle de Poly<Fp64>::gcd_classic_w con el paso exacto de siempre
// (euclides::resto, una inversión K.inv por paso) y con el paso sin inversión
// (euclides::resto_sin_inv, tres productos por coeficiente), sobre pares
// aleatorios de grados n y n - 1 (cociente de grado 1 en casi todos los pasos),
// rotando entre 16 pares.  Las dos variantes se miden intercaladas y se
// comprueba que dan el mismo mcd mónico.  La última columna es el tiempo de
// una inversión K.inv.  Sirve para fijar euclides::sin_inv_max.
//
//   g++ -std=c++23 -O3 -Iinclude bench/calibra_sininv.cpp -lgmpxx -lgmp -static -o build/calibra_sininv.exe
#include "alcp/alcp.hpp"

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <vector>

using namespace alcp;
using reloj = std::chrono::steady_clock;
using W = euclides::W;

// El bucle de gcd_classic_w sobre palabras; devuelve el mcd mónico.
static std::vector<W> mcd(const Fp64& K, std::vector<W> A, std::vector<W> B, bool sin_inv) {
    const W p = K.modulus64();
    int da = static_cast<int>(A.size()) - 1, db = static_cast<int>(B.size()) - 1;
    while (db >= 0) {
        const int dr = (sin_inv && da == db + 1 && db >= 1)
                           ? euclides::resto_sin_inv(A, da, B, db, p)
                           : euclides::resto(A, da, B, db, K.inv(B[static_cast<std::size_t>(db)]), p, nullptr);
        std::swap(A, B);
        da = db;
        db = dr;
    }
    A.resize(static_cast<std::size_t>(da) + 1);
    const W il = K.inv(A.back());
    for (auto& x : A) x = K.mul(x, il);
    return A;
}

template <class Fn>
double medir_ns(Fn&& fn) {
    int veces = 0;
    const auto t0 = reloj::now();
    double dt = 0;
    do {
        fn(veces % 16);
        ++veces;
        dt = std::chrono::duration<double, std::nano>(reloj::now() - t0).count();
    } while (dt < 2.0e7);
    return dt / veces;
}

static void calibrar(const BigInt& pb, const char* nombre) {
    const Fp64 K(pb);
    std::printf("\n%s\n%7s %12s %12s %8s %10s\n", nombre, "n", "exacto ns", "sin inv ns", "x", "K.inv ns");
    std::vector<W> xs(1024);
    for (auto& x : xs) do { x = K.random(); } while (x == 0);
    volatile W sumidero = 0;
    for (int n : {8, 16, 24, 32, 48, 64, 100, 128, 192, 256, 384, 512, 768, 1024, 2048, 4096}) {
        std::vector<std::vector<W>> as, bs;
        for (int i = 0; i < 16; ++i) {
            as.push_back(Poly<Fp64>::random(K, n).coeffs());
            bs.push_back(Poly<Fp64>::random(K, n - 1).coeffs());
            if (mcd(K, as[i], bs[i], false) != mcd(K, as[i], bs[i], true)) std::printf("  ¡MCD DISTINTO! n = %d\n", n);
        }
        double e = 1e300, s = 1e300;
        for (int tanda = 0; tanda < 5; ++tanda) {  // intercaladas, la mejor tanda
            e = std::min(e, medir_ns([&](int i) { sumidero = sumidero + mcd(K, as[i], bs[i], false).size(); }));
            s = std::min(s, medir_ns([&](int i) { sumidero = sumidero + mcd(K, as[i], bs[i], true).size(); }));
        }
        const double inv = medir_ns([&](int i) {
            W t = 0;
            for (int j = 0; j < 64; ++j) t += K.inv(xs[static_cast<std::size_t>((i * 64 + j) & 1023)]);
            sumidero = sumidero + t;
        }) / 64;
        std::printf("%7d %12.0f %12.0f %8.2f %10.1f\n", n, e, s, e / s, inv);
    }
}

int main() {
    set_seed(20261111);
    calibrar(BigInt(101), "F_101 (7 bits)");
    calibrar(BigInt(4093), "F_4093 (12 bits)");
    calibrar(BigInt(8191), "F_8191 (13 bits)");
    calibrar(BigInt(65521), "F_65521 (16 bits)");
    calibrar(BigInt(1048573), "F_1048573 (20 bits)");
    calibrar(BigInt(998244353), "F_998244353 (30 bits)");
    calibrar((BigInt(1) << 31) - 1, "F_(2^31-1) (31 bits)");
    calibrar(BigInt("4294967311"), "F_4294967311 (33 bits)");
    calibrar((BigInt(1) << 61) - 1, "F_(2^61-1) (61 bits)");
    calibrar(BigInt("4179340454199820289"), "F_(29·2^57+1) (62 bits)");
    return 0;
}
