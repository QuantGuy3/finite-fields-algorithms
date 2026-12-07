// test_fase12_ext.cpp — Fase 12: Euclides extendido en sitio en los cuerpos
// con acumulación perezosa que no son Fp64 (FpN<2>, FpN<3>, FpN<4>, Fp con GMP,
// Fq, Fq64, FqTab, FqSwar).
//
// gcd_ext_classic y la cola de gcd_ext (lo que queda tras el half-GCD) trabajan
// ahora sobre vectores que se rotan: con cociente de grado 1, cada coeficiente
// del resto y de los dos cofactores es una suma perezosa (paso exacto o paso
// sin inversión); con otro cociente, el paso de siempre con polinomios.  En el
// paso sin inversión resto y cofactores llevan un factor escalar común, pero
// el mcd mónico y los cofactores finales deben ser EXACTAMENTE los de siempre.
//
//   1. gcd_ext_classic y gcd_ext frente a gcd_ext_original (el bucle anterior,
//      que sigue en la librería como referencia) y frente a la identidad de
//      Bézout, con pares (n, n - 1), (n, n), (n, n/3), (n/2, n), factor común,
//      divisibilidad exacta, cocientes de grado 3 y caídas de grado, ceros y
//      constantes.  El paso sin inversión se usa mientras el tamaño del paso
//      (grado del divisor más coeficientes de los cofactores, que va de n a
//      2n) no pasa del límite T del cuerpo: los grados cubren n < T/2 (todo
//      sin inversión), T/2 < n < T (cambio a mitad del cálculo) y n > T (todo
//      exacto), y los dos lados del umbral del half-GCD.
//   2. inv_mod frente al cofactor del algoritmo original.
//   3. Generador aleatorio en frío: con un cuerpo recién creado, mismo
//      resultado, mismo siguiente aleatorio y mismo estado de la caché FFT que
//      el algoritmo original, por debajo y por encima de los 64 coeficientes
//      (donde el original puede pedir la raíz de la FFT y el camino nuevo se
//      retira), y con la caché ya llena.
#include "alcp/alcp.hpp"
#include "check.hpp"

#include <cstdio>
#include <string>
#include <vector>

using namespace alcp;

namespace {

template <class P>
bool iguales(const typename P::ExtGcd& u, const typename P::ExtGcd& v) {
    return u.g == v.g && u.x == v.x && u.y == v.y;
}

template <class F>
void test_ext(const F& K, const std::vector<int>& grados, const char* nombre) {
    using P = Poly<F>;
    auto comprueba = [&](const P& a, const P& b, const char* que) {
        const auto ref = P::gcd_ext_original(a, b);
        const auto cl = P::gcd_ext_classic(a, b);
        const auto hg = P::gcd_ext(a, b);
        bool ok = iguales<P>(cl, ref) && iguales<P>(hg, ref);
        ok = ok && (cl.x * a + cl.y * b) == cl.g;  // identidad de Bézout
        ok = ok && (cl.g.is_zero() ? (a.is_zero() && b.is_zero()) : K.is_one(cl.g.lead()));
        // En el otro orden (primer cociente nulo cuando deg a < deg b).
        ok = ok && iguales<P>(P::gcd_ext_classic(b, a), P::gcd_ext_original(b, a));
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
        // Cociente de grado 3 en el primer paso y en uno intermedio.
        const P b = P::random(K, n);
        comprueba(P::random(K, 3) * b + P::random(K, n > 2 ? n - 2 : 0), b, "cociente de grado 3");
        const P r2 = P::random(K, n / 2), r1 = P::random(K, 3) * r2 + P::random(K, n / 2 > 1 ? n / 2 - 1 : 0);
        comprueba(P::random(K, 1) * r1 + r2, r1, "cociente de grado 3 intermedio");
        // Caídas de grado (restos con coeficientes altos nulos).
        comprueba(P::monomial(K, static_cast<std::size_t>(n) + 5, K.one()) - uno,
                  P::monomial(K, static_cast<std::size_t>(n), K.one()) - uno, "x^a - 1, x^b - 1");
        comprueba(P::monomial(K, static_cast<std::size_t>(n) + 1, K.one()) + P::random(K, 1),
                  P::monomial(K, static_cast<std::size_t>(n), K.one()) + uno, "binomios");
        // inv_mod (si son coprimos): el cofactor del original, reducido.
        const P a = P::random(K, n > 0 ? n - 1 : 0), m = P::random(K, n) + P::monomial(K, static_cast<std::size_t>(n) + 1, K.one());
        const auto e = P::gcd_ext_original(a, m);
        if (e.g.degree() == 0) CHECK_MSG(P::inv_mod(a, m) == e.x % m, nombre);
    }
    comprueba(P::zero(K), P::random(K, 5), "(0, b)");
    comprueba(P::random(K, 5), P::zero(K), "(a, 0)");
    comprueba(P::zero(K), P::zero(K), "(0, 0)");
    comprueba(P::one(K), P::random(K, 9), "(1, b)");
    comprueba(P::random(K, 0), P::random(K, 0), "constantes");
    comprueba(P::random(K, 1), P::random(K, 0), "(lineal, constante)");
}

// Cuerpo recién creado y misma semilla: el camino nuevo y el original dejan el
// generador y la caché FFT en el mismo estado.  Con `calentar`, antes se hace
// un producto de 64 coeficientes o más, que llena la caché si el cuerpo tiene
// FFT (y entonces el camino en sitio se usa también con grados grandes).
template <class F, class Crea>
void test_frio(Crea crea, int n, bool calentar, const char* nombre) {
    using P = Poly<F>;
    BigInt t[2];
    bool v[2];
    std::vector<typename P::ExtGcd> r;
    for (int nuevo = 0; nuevo < 2; ++nuevo) {
        set_seed(4242);
        const F K = crea();
        const P a = P::random(K, n), b = P::random(K, n - 1);
        if (calentar) (void)(P::random(K, 40) * P::random(K, 40));
        r.push_back(nuevo ? P::gcd_ext_classic(a, b) : P::gcd_ext_original(a, b));
        t[nuevo] = rand_below(BigInt(1000000007));
        v[nuevo] = K.fft_cache_.empty();
    }
    CHECK_MSG(iguales<P>(r[0], r[1]) && t[0] == t[1] && v[0] == v[1], nombre);
    // Lo mismo con gcd_ext (half-GCD si el grado llega al umbral).
    r.clear();
    for (int nuevo = 0; nuevo < 2; ++nuevo) {
        set_seed(4243);
        const F K = crea();
        const P a = P::random(K, n), b = P::random(K, n - 1);
        if (calentar) (void)(P::random(K, 40) * P::random(K, 40));
        r.push_back(nuevo ? P::gcd_ext(a, b) : P::gcd_ext_original(a, b));
        t[nuevo] = rand_below(BigInt(1000000007));
        v[nuevo] = K.fft_cache_.empty();
    }
    CHECK_MSG(iguales<P>(r[0], r[1]) && t[0] == t[1] && v[0] == v[1], nombre);
}

}  // namespace

int main() {
    const BigInt m61 = (BigInt(1) << 61) - 1, m127 = (BigInt(1) << 127) - 1;
    const BigInt gold = (BigInt(1) << 64) - (BigInt(1) << 32) + 1;
    const BigInt p192 = (BigInt(1) << 192) - (BigInt(1) << 64) - 1;
    const BigInt p256("52435875175126190479447740508185965837690552500527637822603658699938581184513");
    set_seed(20261115);

    {  // FpN<2>: T = 320; half-GCD de gcd_ext desde 768.
        const FpN2 n127(m127), ngold(gold);
        test_ext(n127, {1, 2, 3, 16, 79, 80, 81, 159, 160, 161, 200, 300, 319, 320, 321, 767, 768, 800}, "ext F_(2^127-1) (FpN2)");
        test_ext(ngold, {1, 2, 9, 40, 62, 63, 64, 81, 200}, "ext F_(2^64-2^32+1) (FpN2)");
    }
    {  // FpN<3>: T = 224.  FpN<4>: T = 144.  Half-GCD desde 768.
        const FpN3 n192(p192);
        const FpN4 n256(p256);
        test_ext(n192, {1, 2, 5, 40, 111, 112, 113, 150, 223, 224, 225, 230, 770}, "ext 2^192-2^64-1 (FpN<3>)");
        test_ext(n256, {1, 2, 5, 40, 62, 63, 64, 71, 72, 73, 100, 143, 144, 145, 230, 770}, "ext r de BLS12-381 (FpN<4>)");
    }
    {  // Fp con GMP: T = bits/2 + 16 entre 24 y 144 (24 con 1 y 7 bits, 31 con 30, 143 con 255);
       // half-GCD de gcd_ext desde 384.
        const Fp g2(BigInt(2)), g101(BigInt(101)), gntt(BigInt(998244353)), g256(p256);
        test_ext(g2, {1, 2, 3, 4, 5, 6, 11, 12, 13, 18, 23, 24, 25, 40, 127, 128, 130}, "ext F_2 (Fp GMP)");
        test_ext(g101, {1, 2, 3, 4, 5, 6, 12, 18, 24, 25, 40, 130, 200}, "ext F_101 (Fp GMP)");
        test_ext(gntt, {1, 2, 6, 9, 15, 16, 20, 30, 31, 32, 40, 62, 63, 64, 127, 128, 129, 200, 383, 384, 400}, "ext F_998244353 (Fp GMP)");
        test_ext(g256, {1, 2, 3, 16, 62, 63, 64, 71, 72, 100, 127, 128, 129, 142, 143, 144, 150, 383, 384, 390}, "ext primo de 255 bits (Fp GMP)");
    }
    {  // Fq64 y Fq: T = 72; half-GCD de gcd_ext desde 192 (p de hasta 32 bits) o 512.
        const Fq64 w4(Fp64(BigInt(2)), std::vector<BigInt>{1, 1, 1});
        const Fq64 w9(Fp64(BigInt(3)), std::vector<BigInt>{1, 0, 1});
        const Fq64 wm61(Fp64(m61), std::vector<BigInt>{1, 0, 1});
        test_ext(w4, {1, 2, 5, 35, 36, 37, 50, 71, 72, 73, 100, 191, 192, 200}, "ext F_4 (Fq64)");
        test_ext(w9, {1, 2, 5, 35, 36, 37, 50, 71, 72, 73, 200}, "ext F_9 (Fq64)");
        test_ext(wm61, {1, 2, 5, 35, 36, 37, 50, 62, 63, 64, 71, 72, 73, 195, 511, 512, 520}, "ext F_((2^61-1)^2) (Fq64)");
        const Fq g49(Fp(BigInt(7)), std::vector<BigInt>{1, 0, 1});  // x^2 + 1 (7 = 3 mod 4)
        const Fq gm127(Fp(m127), std::vector<BigInt>{1, 0, 1});
        test_ext(g49, {1, 2, 5, 35, 36, 37, 50, 72, 73}, "ext F_49 (Fq GMP)");
        test_ext(gm127, {1, 2, 5, 35, 36, 37, 50, 72, 73}, "ext F_((2^127-1)^2) (Fq GMP)");
    }
    {  // FqTab: T = 448 y sin paso exacto en sitio (en sitio solo si los tamaños de a y b
       // suman <= 448; si no, el bucle original); half-GCD de gcd_ext desde 4096.
       // FqSwar: T = 12; half-GCD desde 192.
        const FqTab t256(BigInt(256)), t2187(BigInt(3), 7), t2401(BigInt(7), 4);
        const std::vector<int> g{1, 2, 5, 31, 32, 33, 34, 66, 130, 191, 192, 200, 222, 223, 224, 225, 230};
        test_ext(t256, g, "ext F_256 (FqTab)");
        test_ext(t2187, g, "ext F_(3^7) (FqTab)");
        test_ext(t2401, {1, 2, 5, 32, 34, 130, 200, 223, 224, 230}, "ext F_(7^4) (FqTab)");
        test_ext(t256, {4095, 4096}, "ext F_256 (FqTab), half-GCD");
        const FqSwar s330(BigInt(3), 30), s217(BigInt(2), 17);
        test_ext(s330, {1, 2, 3, 5, 6, 7, 8, 11, 12, 13, 18, 40, 191, 192, 200}, "ext F_(3^30) (FqSwar)");
        test_ext(s217, {1, 2, 5, 6, 7, 9, 12, 13, 18, 40}, "ext F_(2^17) (FqSwar)");
    }

    // Generador en frío.  Con FFT de 64 y grado >= 63 el original puede pedir
    // la raíz (según el cuerpo): el camino nuevo se retira y debe coincidir.
    for (int n : {20, 40, 62, 63, 64, 100, 150}) {
        for (bool calentar : {false, true}) {
            test_frio<Fp>([] { return Fp(BigInt(998244353)); }, n, calentar, "RNG ext en frío F_998244353 (Fp GMP)");
            test_frio<Fp>([] { return Fp(BigInt(193)); }, n, calentar, "RNG ext en frío F_193 (Fp GMP)");
            test_frio<Fp>([&] { return Fp(p256); }, n, calentar, "RNG ext en frío primo de 255 bits (Fp GMP)");
            test_frio<FpN2>([&] { return FpN2(gold); }, n, calentar, "RNG ext en frío F_(2^64-2^32+1) (FpN2)");
            test_frio<FpN2>([&] { return FpN2(m127); }, n, calentar, "RNG ext en frío F_(2^127-1) (FpN2)");
            test_frio<FpN4>([&] { return FpN4(p256); }, n, calentar, "RNG ext en frío r de BLS12-381 (FpN<4>)");
            test_frio<Fq64>([&] { return Fq64(Fp64(m61), std::vector<BigInt>{1, 0, 1}); }, n, calentar,
                            "RNG ext en frío F_((2^61-1)^2) (Fq64)");
            test_frio<FqTab>([] { return FqTab(BigInt(31), 2); }, n, calentar, "RNG ext en frío F_961 (FqTab)");
            test_frio<FqTab>([] { return FqTab(BigInt(256)); }, n, calentar, "RNG ext en frío F_256 (FqTab)");
        }
    }
    return check::summary("test_fase12_ext");
}
