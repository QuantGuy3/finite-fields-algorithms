// calibra_hgcd_nivel.cpp — ¿Desde qué grado compensa UN nivel de half-GCD en gcd? (fase 9)
//
// Compilar con -DALCP_HGCD_UMBRAL=n: Poly::gcd con entradas de grados n y n - 1
// hace entonces exactamente un paso de half-GCD (que baja el grado a ~n/2) y
// termina con el Euclides clásico.  El programa mide eso frente al clásico
// completo, intercalados, en ese único grado n.  El umbral de gcd es el menor
// n en que el paso de half-GCD gana; se repite la compilación con cada n
// candidato (256, 384, 512, 768, 1024, 1536, 2048, 3072, 4096, 6144, 8192...).
// Complementa a calibra_hgcd.cpp, que barre todos los grados con un umbral
// fijo (y, por debajo de 2·umbral, mide varios niveles a la vez).
//
// Por defecto mide Fp64; con -DOTROS_CUERPOS (fase 10), los cuerpos que usan el
// Euclides en sitio genérico: FpN2, Fp (GMP), Fq64, FqTab y FqSwar.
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

// nmax: grado máximo que se mide con este cuerpo (los cuerpos lentos, menos).
template <class F>
void medir(const F& K, const char* nombre, int nmax = 1 << 30) {
    using P = Poly<F>;
    const int n = ALCP_HGCD_UMBRAL;
    if (n > nmax) return;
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

// Fase 11: lo mismo para gcd_ext (half-GCD desde ALCP_HGCD_UMBRAL frente a
// gcd_ext_classic).  Solo con -DSOLO_FPN.
template <class F>
void medir_ext(const F& K, const char* nombre, int nmax = 1 << 30) {
    using P = Poly<F>;
    const int n = ALCP_HGCD_UMBRAL;
    if (n > nmax) return;
    // Si el cuerpo tiene FFT, este producto llena su caché: con la caché vacía
    // gcd_ext se retira al clásico original para no alterar el generador.
    (void)(P::random(K, 79) * P::random(K, 79));
    std::vector<P> as, bs;
    for (int i = 0; i < 4; ++i) {
        as.push_back(P::random(K, n));
        bs.push_back(P::random(K, n - 1));
        if (!(P::gcd_ext(as[i], bs[i]).x == P::gcd_ext_classic(as[i], bs[i]).x)) std::printf("  ¡MCD EXTENDIDO DISTINTO!\n");
    }
    double c = 1e300, h = 1e300;
    for (int tanda = 0; tanda < 5; ++tanda) {
        c = std::min(c, medir_us([&](int i) { (void)P::gcd_ext_classic(as[i], bs[i]); }));
        h = std::min(h, medir_us([&](int i) { (void)P::gcd_ext(as[i], bs[i]); }));
    }
    std::printf("%-26s n = %6d   ext clásico %8.1f us   ext con hgcd %12.1f us   %5.2fx\n", nombre, n, c, h, c / h);
}

int main() {
    set_seed(20261111);
#ifndef OTROS_CUERPOS
    medir(Fp64(BigInt(998244353)), "F_998244353 (NTT)");
    medir(Fp64(BigInt(65537)), "F_65537 (NTT)");
    medir(Fp64(BigInt("4179340454199820289")), "F_(29·2^57+1) (NTT)");
    medir(Fp64(BigInt(101)), "F_101");
    medir(Fp64(BigInt(65521)), "F_65521");
    medir(Fp64(BigInt(1048573)), "F_1048573");
    medir(Fp64((BigInt(1) << 31) - 1), "F_(2^31-1)");
    medir(Fp64(BigInt("4294967311")), "F_4294967311");
    medir(Fp64((BigInt(1) << 61) - 1), "F_(2^61-1)");
#else
    const BigInt m61 = (BigInt(1) << 61) - 1, m127 = (BigInt(1) << 127) - 1;
    const BigInt p256("52435875175126190479447740508185965837690552500527637822603658699938581184513");
#ifdef SOLO_FPN  // -DSOLO_FPN: solo FpN<4> y FpN<3> (fase 11)
    const BigInt p192 = (BigInt(1) << 192) - (BigInt(1) << 64) - 1;
#ifndef SOLO_EXT
    medir(FpN4(p256), "255 bits (FpN<4>)");
    medir(FpN3(p192), "2^192 - 2^64 - 1 (FpN<3>)");
#endif
    medir_ext(FpN4(p256), "255 bits (FpN<4>)", 2048);
    medir_ext(FpN3(p192), "2^192 - 2^64 - 1 (FpN<3>)", 2048);
    return 0;
#endif
#ifdef EXT_OTROS  // -DEXT_OTROS: gcd_ext en los cuerpos genéricos (fase 12)
    medir_ext(FpN2(m127), "F_(2^127-1) (FpN2)", 2048);
    medir_ext(FpN4(p256), "255 bits (FpN<4>)", 2048);
    medir_ext(Fp(BigInt(998244353)), "F_998244353 (Fp GMP)", 1024);
    medir_ext(Fp(p256), "255 bits (Fp GMP)", 1024);
    medir_ext(Fp((BigInt(1) << 521) - 1), "2^521 - 1 (Fp GMP)", 768);
    medir_ext(FqTab(BigInt(256)), "F_256 (FqTab)", 8192);
    medir_ext(FqTab(BigInt(7), 4), "F_(7^4) (FqTab)", 8192);
    medir_ext(Fq64(Fp64(BigInt(3)), std::vector<BigInt>{1, 0, 1}), "F_9 (Fq64)", 1024);
    medir_ext(Fq64(Fp64(m61), std::vector<BigInt>{1, 0, 1}), "F_((2^61-1)^2) (Fq64)", 1024);
    medir_ext(FqSwar(BigInt(3), 30), "F_(3^30) (FqSwar)", 512);
    return 0;
#endif
    medir(FpN2(m127), "F_(2^127-1) (FpN2)");
    medir(Fp(BigInt(998244353)), "F_998244353 (Fp GMP)", 2048);
    medir(Fp(m127), "F_(2^127-1) (Fp GMP)", 2048);
    medir(Fp(p256), "255 bits (Fp GMP)", 2048);
    medir(FqTab(BigInt(256)), "F_256 (FqTab)");
    medir(FqTab(BigInt(7), 4), "F_(7^4) (FqTab)");
    medir(Fq64(Fp64(BigInt(3)), std::vector<BigInt>{1, 0, 1}), "F_9 (Fq64)", 2048);
    medir(Fq64(Fp64(m61), std::vector<BigInt>{1, 0, 1}), "F_((2^61-1)^2) (Fq64)", 2048);
    medir(FqSwar(BigInt(3), 30), "F_(3^30) (FqSwar)", 512);
#endif
    return 0;
}
