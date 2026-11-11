// calibra_hgcd_nivel.cpp — ¿Desde qué grado compensa UN nivel de half-GCD en gcd? (fase 9)
//
// Compilar con -DALCP_HGCD_UMBRAL=n: Poly<Fp64>::gcd con entradas de grados n y
// n - 1 hace entonces exactamente un paso de half-GCD (hgcd_rem_w, que baja el
// grado a ~n/2) y termina con el Euclides clásico.  El programa mide eso frente
// al clásico completo, intercalados, en ese único grado n.  El umbral de gcd
// es el menor n en que el paso de half-GCD gana; se repite la compilación con
// cada n candidato (1024, 1536, 2048, 3072, 4096, 6144, 8192, 12288, 16384).
// Complementa a calibra_hgcd.cpp, que barre todos los grados con un umbral
// fijo (y, por debajo de 2·umbral, mide varios niveles a la vez).
//
//   g++ -std=c++23 -O3 -DALCP_HGCD_UMBRAL=4096 -Iinclude bench/calibra_hgcd_nivel.cpp -lgmpxx -lgmp -static -o build/calibra_hgcd_nivel.exe
#include "alcp/alcp.hpp"

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <vector>

#ifndef ALCP_HGCD_UMBRAL
#error "compilar con -DALCP_HGCD_UMBRAL=n (el grado que se quiere medir)"
#endif

using namespace alcp;
using reloj = std::chrono::steady_clock;

template <class Fn>
double medir_us(Fn&& fn) {
    int veces = 0;
    const auto t0 = reloj::now();
    double dt = 0;
    do {
        fn(veces % 4);
        ++veces;
        dt = std::chrono::duration<double, std::micro>(reloj::now() - t0).count();
    } while (dt < 150000 || veces < 4);
    return dt / veces;
}

static void medir(const BigInt& p, const char* nombre) {
    using P = Poly<Fp64>;
    const Fp64 K(p);
    const int n = ALCP_HGCD_UMBRAL;
    std::vector<P> as, bs;
    for (int i = 0; i < 4; ++i) {
        as.push_back(P::random(K, n));
        bs.push_back(P::random(K, n - 1));
        if (!(P::gcd(as[i], bs[i]) == P::gcd_classic(as[i], bs[i]))) std::printf("  ¡MCD DISTINTO!\n");
    }
    double c = 1e300, h = 1e300;
    for (int tanda = 0; tanda < 5; ++tanda) {  // intercaladas, la mejor tanda
        c = std::min(c, medir_us([&](int i) { (void)P::gcd_classic(as[i], bs[i]); }));
        h = std::min(h, medir_us([&](int i) { (void)P::gcd(as[i], bs[i]); }));
    }
    std::printf("%-26s n = %6d   clásico %10.1f us   un nivel de hgcd %10.1f us   %5.2fx\n", nombre, n, c, h, c / h);
}

int main() {
    set_seed(20261111);
    medir(BigInt(998244353), "F_998244353 (NTT)");
    medir(BigInt(65537), "F_65537 (NTT)");
    medir(BigInt("4179340454199820289"), "F_(29·2^57+1) (NTT)");
    medir(BigInt(101), "F_101");
    medir(BigInt(65521), "F_65521");
    medir(BigInt(1048573), "F_1048573");
    medir((BigInt(1) << 31) - 1, "F_(2^31-1)");
    medir(BigInt("4294967311"), "F_4294967311");
    medir((BigInt(1) << 61) - 1, "F_(2^61-1)");
    return 0;
}
