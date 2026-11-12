// test_fase10_mcd.cpp — Fase 10: Euclides en sitio en los cuerpos con
// acumulación perezosa que no son Fp64 (FpN2, Fp con GMP, Fq, Fq64, FqTab,
// FqSwar).
//
// gcd y gcd_classic trabajan ahora sobre dos vectores y, con cociente de grado
// 1, sin inversión (divisor pequeño) o con el paso exacto en sitio; los demás
// cocientes siguen con a % b.  Los restos intermedios pueden llevar un factor
// escalar, pero el mcd mónico debe ser el de siempre.
//
//   1. gcd y gcd_classic frente a una copia del bucle anterior (a % b) y
//      frente a gcd_ext, con pares (n, n - 1), (n, n), (n, n/3), (n/2, n),
//      factor común, divisibilidad exacta, cuadrados, binomios x^a - 1
//      (cocientes de grado alto y caídas de grado), f y f', ceros y
//      constantes, con n a ambos lados del límite del paso sin inversión de
//      cada cuerpo y del umbral de half-GCD.
//   2. Generador aleatorio en frío: gcd no consume el generador ni llena la
//      caché FFT, como el bucle anterior.
#include "alcp/alcp.hpp"
#include "check.hpp"

#include <cstdio>
#include <string>
#include <vector>

using namespace alcp;

namespace {

// Copia del bucle de gcd_classic anterior.
template <class F>
Poly<F> mcd_anterior(Poly<F> a, Poly<F> b) {
    while (!b.is_zero()) {
        Poly<F> r = a % b;
        a = std::move(b);
        b = std::move(r);
    }
    return a.is_zero() ? a : a.monic();
}

template <class F>
void test_mcd(const F& K, const std::vector<int>& grados, int max_ext, const char* nombre) {
    using P = Poly<F>;
    auto comprueba = [&](const P& a, const P& b, const char* que) {
        const P ref = mcd_anterior(a, b);
        bool ok = P::gcd(a, b) == ref && P::gcd_classic(a, b) == ref && P::gcd(b, a) == mcd_anterior(b, a);
        if (ok && a.degree() <= max_ext && !(a.is_zero() && b.is_zero())) ok = P::gcd_ext(a, b).g == ref;
        if (!ok) std::printf("    caso: %s, %s, grados %d y %d\n", nombre, que, a.degree(), b.degree());
        CHECK_MSG(ok, nombre);
    };
    const P uno = P::one(K);
    for (int n : grados) {
        comprueba(P::random(K, n), P::random(K, n - 1), "(n, n-1)");
        comprueba(P::random(K, n), P::random(K, n), "(n, n)");
        comprueba(P::random(K, n), P::random(K, n / 3), "(n, n/3)");
        comprueba(P::random(K, n / 2), P::random(K, n), "(n/2, n)");
        const P c = P::random(K, n / 4 + 1);
        comprueba(P::random(K, n) * c, P::random(K, n - 1) * c, "factor común");
        comprueba(P::random(K, n) * c, c, "divisible");
        comprueba(c * c, c, "cuadrado");
        comprueba(P::monomial(K, static_cast<std::size_t>(n) + 5, K.one()) - uno,
                  P::monomial(K, static_cast<std::size_t>(n), K.one()) - uno, "x^a - 1, x^b - 1");
        comprueba(P::monomial(K, static_cast<std::size_t>(n) + 1, K.one()) + P::random(K, 1),
                  P::monomial(K, static_cast<std::size_t>(n), K.one()) + uno, "binomios");
        const P f = P::random(K, n) * c * c;
        comprueba(f, f.derivative(), "f, f'");
    }
    comprueba(P::zero(K), P::random(K, 5), "(0, b)");
    comprueba(P::random(K, 5), P::zero(K), "(a, 0)");
    comprueba(P::zero(K), P::zero(K), "(0, 0)");
    comprueba(P::one(K), P::random(K, 9), "(1, b)");
    comprueba(P::random(K, 0), P::random(K, 0), "constantes");
}

template <class F, class Crea>
void test_frio(Crea crea, int n, const char* nombre) {
    using P = Poly<F>;
    set_seed(999);
    const F K1 = crea();
    const P a1 = P::random(K1, n), b1 = P::random(K1, n - 1);
    const P g1 = P::gcd(a1 * a1, b1 * a1);
    const BigInt t1 = rand_below(BigInt(1000000007));
    const bool v1 = K1.fft_cache_.empty();

    set_seed(999);
    const F K2 = crea();
    const P a2 = P::random(K2, n), b2 = P::random(K2, n - 1);
    const P g2 = mcd_anterior(a2 * a2, b2 * a2);
    const BigInt t2 = rand_below(BigInt(1000000007));
    const bool v2 = K2.fft_cache_.empty();

    CHECK_MSG(g1 == g2 && t1 == t2 && v1 == v2, nombre);
}

}  // namespace

int main() {
    const BigInt m61 = (BigInt(1) << 61) - 1, m127 = (BigInt(1) << 127) - 1;
    const BigInt gold = (BigInt(1) << 64) - (BigInt(1) << 32) + 1;
    const BigInt p256("52435875175126190479447740508185965837690552500527637822603658699938581184513");
    set_seed(20261113);

    {  // FpN2: paso sin inversión hasta divisor de grado 160.
        const FpN2 n127(m127), ngold(gold);
        const std::vector<int> g{1, 2, 3, 8, 17, 64, 159, 160, 161, 162, 200, 330};
        test_mcd(n127, g, 120, "mcd F_(2^127-1) (FpN2)");
        test_mcd(ngold, {1, 2, 5, 33, 160, 162, 200}, 120, "mcd F_(2^64-2^32+1) (FpN2)");
        test_mcd(n127, {2047, 2048, 2049}, 0, "mcd F_(2^127-1) (FpN2), umbral de half-GCD");
    }
    {  // Fp con GMP: límite = bits / 2 (15 con 30 bits, 127 con 255; mínimo 8); half-GCD desde 640.
        const Fp g2(BigInt(2)), g101(BigInt(101)), gntt(BigInt(998244353)), g256(p256);
        test_mcd(g2, {1, 2, 7, 8, 9, 10, 40, 100}, 100, "mcd F_2 (Fp GMP)");
        test_mcd(g101, {1, 2, 7, 8, 9, 10, 40, 200}, 100, "mcd F_101 (Fp GMP)");
        test_mcd(gntt, {1, 2, 14, 15, 16, 17, 40, 130, 384, 639, 640, 641, 700}, 130, "mcd F_998244353 (Fp GMP)");
        test_mcd(g256, {1, 2, 3, 16, 126, 127, 128, 129, 150, 390, 640, 645}, 60, "mcd primo de 255 bits (Fp GMP)");
    }
    {  // Fq y Fq64: límite 64; half-GCD desde 384 (p pequeño) o 1024 (p grande).
        const Fq64 w4(Fp64(BigInt(2)), std::vector<BigInt>{1, 1, 1});
        const Fq64 w9(Fp64(BigInt(3)), std::vector<BigInt>{1, 0, 1});
        const Fq64 wm61(Fp64(m61), std::vector<BigInt>{1, 0, 1});
        const std::vector<int> g{1, 2, 3, 9, 33, 63, 64, 65, 66, 100};
        test_mcd(w4, g, 70, "mcd F_4 (Fq64)");
        test_mcd(w9, g, 70, "mcd F_9 (Fq64)");
        test_mcd(wm61, g, 70, "mcd F_((2^61-1)^2) (Fq64)");
        test_mcd(w9, {383, 384, 390}, 0, "mcd F_9 (Fq64), umbral de half-GCD");
        test_mcd(wm61, {1023, 1024, 1030}, 0, "mcd F_((2^61-1)^2) (Fq64), umbral de half-GCD");
        const Fq g9(Fp(BigInt(3)), std::vector<BigInt>{1, 0, 1});
        test_mcd(g9, {1, 2, 5, 33, 64, 66}, 40, "mcd F_9 (Fq GMP)");
    }
    {  // FqTab: en sitio solo con divisor de grado <= 64, y sin half-GCD en gcd (antes, desde 384).
       // FqSwar: sin inversión hasta 16.
        const FqTab t256(BigInt(256)), t2187(BigInt(3), 7), t2401(BigInt(7), 4);
        const std::vector<int> g{1, 2, 3, 9, 33, 63, 64, 65, 66, 67, 130, 300, 390, 500};
        test_mcd(t256, g, 130, "mcd F_256 (FqTab)");
        test_mcd(t2187, g, 130, "mcd F_(3^7) (FqTab)");
        test_mcd(t2401, {1, 2, 5, 64, 66, 130}, 130, "mcd F_(7^4) (FqTab)");
        const FqSwar s330(BigInt(3), 30), s217(BigInt(2), 17);
        test_mcd(s330, {1, 2, 3, 8, 15, 16, 17, 18, 40}, 20, "mcd F_(3^30) (FqSwar)");
        test_mcd(s217, {1, 2, 5, 16, 18, 40}, 20, "mcd F_(2^17) (FqSwar)");
    }

    test_frio<Fp>([] { return Fp(BigInt(998244353)); }, 40, "RNG mcd en frío F_998244353 (Fp GMP)");
    test_frio<Fp>([] { return Fp(BigInt(193)); }, 40, "RNG mcd en frío F_193 (Fp GMP)");
    test_frio<FpN2>([gold] { return FpN2(gold); }, 40, "RNG mcd en frío F_(2^64-2^32+1) (FpN2)");
    test_frio<Fq64>([] { return Fq64(BigInt(31), 2); }, 40, "RNG mcd en frío F_961 (Fq64)");
    test_frio<FqTab>([] { return FqTab(BigInt(31), 2); }, 40, "RNG mcd en frío F_961 (FqTab)");

    return check::summary("test_fase10_mcd");
}
