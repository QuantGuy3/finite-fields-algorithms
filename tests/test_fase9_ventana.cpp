// test_fase9_ventana.cpp — Fase 9: pow_mod con base general y ventana deslizante.
//
// Poly::pow_mod(a, k, m) con a cualquiera precalcula potencias impares de a y
// recorre k por ventanas cuando eso ahorra productos y ningún producto puede
// pedir la raíz de la FFT.  a^k mod m es único: el resultado debe ser el de
// siempre.
//
//   1. Oráculo independiente: a^k mod m multiplicando k veces por a.
//   2. Misma salida que una copia del pow_mod anterior (de derecha a izquierda)
//      con la caché FFT llena: bases aleatorias, sin reducir, constantes, nulas
//      y múltiplos del módulo; exponentes densos (2^j - 1, (q^r - 1)/2),
//      dispersos (2^j, 2^j + 1), con ventanas de todos los anchos y en las
//      fronteras del plan (7-9 bits).
//   3. Generador aleatorio en frío: sobre un cuerpo recién creado y con la
//      misma semilla, la versión nueva y la copia dejan igual el siguiente
//      rand_below y la caché FFT, con y sin FFT, a ambos lados de deg m = 33.
#include "alcp/alcp.hpp"
#include "apoyo.hpp"
#include "apoyo_potencias.hpp"
#include "check.hpp"

#include <cstdio>
#include <string>
#include <vector>

using namespace alcp;
using namespace apoyo;

namespace {

template <class F>
Poly<F> pow_ingenuo(const Poly<F>& a, unsigned long k, const Poly<F>& m) {
    Poly<F> r = Poly<F>::one(a.field()) % m;
    for (unsigned long i = 0; i < k; ++i) r = (r * a) % m;
    return r;
}

// Base: 0 = aleatoria de grado n - 1, 1 = aleatoria de grado 2n + 3 (sin
// reducir), 2 = constante, 3 = x + 1, 4 = cero, 5 = múltiplo de m.
template <class F>
Poly<F> base(const F& K, const Poly<F>& m, int tipo) {
    using P = Poly<F>;
    const int n = m.degree();
    switch (tipo) {
        case 0: return P::random(K, n - 1);
        case 1: return P::random(K, 2 * n + 3);
        case 2: return P::random(K, 0);
        case 3: return P::variable(K) + P::one(K);
        case 4: return P::zero(K);
        default: return m * P::random(K, 2);
    }
}

// Exponentes: densos, dispersos y en las fronteras del plan de ventanas.
template <class F>
std::vector<BigInt> exponentes(const F& K, Exponentes exps) {
    const BigInt q = K.cardinality();
    std::vector<BigInt> v;
    for (long e : {0L, 1L, 2L, 3L, 7L, 100L, 127L, 128L, 129L, 170L, 255L, 256L, 257L, 365L, 511L, 1023L, 65535L,
                   65537L, 43690L, 21845L, 987654321L})
        v.push_back(BigInt(e));
    v.push_back(q);
    v.push_back((q - 1) / 2 + 1);
    v.push_back(BigInt((q * q - 1) / 2));
    v.push_back((BigInt(1) << 61) - 1);
    v.push_back(BigInt("123456789012345678901234567890123456789"));
    if (exps == Exponentes::largos) {
        v.push_back(BigInt((q * q * q * q * q - 1) / 2));
        v.push_back((BigInt(1) << 200) - 1);
        v.push_back((BigInt(1) << 200) + 1);
        v.push_back(BigInt("98765432109876543210987654321098765432109876543210987654321"));
    }
    return v;
}

void detalle(const char* nombre, int n, int tipo, const BigInt& k) {
    std::printf("    caso: %s, grado %d, base %d, k = %s\n", nombre, n, tipo, k.get_str().c_str());
}

// ------------------------------------------------ 1. oráculo independiente
template <class F>
void test_ingenuo(const F& K, const char* nombre) {
    using P = Poly<F>;
    for (int n : {1, 2, 5, 9})
        for (int tipo = 0; tipo < 6; ++tipo) {
            const P m = P::random(K, n);
            const P a = base(K, m, tipo);
            for (unsigned long k : {0ul, 1ul, 2ul, 127ul, 128ul, 255ul, 256ul, 365ul, 511ul, 730ul}) {
                const bool ok = P::pow_mod(a, BigInt(k), m) == pow_ingenuo(a, k, m);
                if (!ok) detalle(nombre, n, tipo, BigInt(k));
                CHECK_MSG(ok, nombre);
            }
        }
}

// ------------------------------------------------ 2. misma salida (caché llena)
template <class F>
void test_caliente(const F& K, const std::vector<int>& grados, Exponentes exps, const char* nombre) {
    using P = Poly<F>;
    if (fft::fft_exponent(K, 64) >= 0) (void)fft::tables(K, 6);  // saca la raíz: caché llena
    unsigned semilla = 9000;
    for (int n : grados) {
        const P m = P::random(K, n);
        const typename P::Reducer red(m);
        for (int tipo = 0; tipo < 6; ++tipo) {
            const P a = base(K, m, tipo);
            for (const BigInt& k : exponentes(K, exps)) {
                set_seed(++semilla);
                const P r1 = P::pow_mod(a, k, m);
                const BigInt t1 = rand_below(BigInt(1000000007));
                set_seed(semilla);
                const P r2 = pow_mod_anterior(a, k, m);
                const BigInt t2 = rand_below(BigInt(1000000007));
                const bool ok = r1 == r2 && t1 == t2 && P::pow_mod(a, k, red) == r2;
                if (!ok) detalle(nombre, n, tipo, k);
                CHECK_MSG(ok, nombre);
            }
        }
    }
}

// ------------------------------------------------ 3. generador en frío
template <class F, class Crea>
void test_frio(Crea crea, const std::vector<int>& grados, Exponentes exps, const char* nombre) {
    using P = Poly<F>;
    unsigned semilla = 300;
    std::vector<BigInt> ks;
    {
        set_seed(1);
        const F K0 = crea();
        ks = exponentes(K0, exps);
    }
    for (int n : grados)
        for (int tipo : {0, 1, 3})
            for (const BigInt& k : ks) {
                set_seed(++semilla);
                const F K1 = crea();
                const P m1 = P::random(K1, n);
                const P a1 = base(K1, m1, tipo);
                const P r1 = P::pow_mod(a1, k, m1);
                const BigInt t1 = rand_below(BigInt(1000000007));
                const bool v1 = K1.fft_cache_.empty();

                set_seed(semilla);
                const F K2 = crea();
                const P m2 = P::random(K2, n);
                const P a2 = base(K2, m2, tipo);
                const P r2 = pow_mod_anterior(a2, k, m2);
                const BigInt t2 = rand_below(BigInt(1000000007));
                const bool v2 = K2.fft_cache_.empty();

                const bool ok = r1 == r2 && t1 == t2 && v1 == v2;
                if (!ok) detalle(nombre, n, tipo, k);
                CHECK_MSG(ok, nombre);
            }
}

}  // namespace

int main() {
    const BigInt m61 = (BigInt(1) << 61) - 1, m127 = (BigInt(1) << 127) - 1;
    const std::vector<int> finos{1, 2, 7, 16, 31, 32, 33, 34, 48, 65, 100};
    const std::vector<int> pocos{1, 3, 32, 33, 40};
    const std::vector<int> frios{1, 16, 32, 33, 34, 65};

    // 1. Oráculo independiente.
    set_seed(20261111);
    {
        const Fp64 w3(3), w101(101), wntt(998244353), w61(m61);
        test_ingenuo(w3, "ingenuo F_3");
        test_ingenuo(w101, "ingenuo F_101");
        test_ingenuo(wntt, "ingenuo F_998244353");
        test_ingenuo(w61, "ingenuo F_(2^61-1)");
        const Fp g127(m127);
        test_ingenuo(g127, "ingenuo F_(2^127-1) (Fp GMP)");
        const FpN2 n127(m127);
        test_ingenuo(n127, "ingenuo F_(2^127-1) (FpN2)");
        const Fq64 w9(Fp64(BigInt(3)), std::vector<BigInt>{1, 0, 1});
        test_ingenuo(w9, "ingenuo F_9");
        const FqTab t256(BigInt(256));
        test_ingenuo(t256, "ingenuo F_256 (FqTab)");
    }

    // 2. Misma salida con la caché FFT llena.
    cuerpos_calientes([](const auto& K, const std::vector<int>& grados, Exponentes exps,
                         const char* n) { test_caliente(K, grados, exps, n); },
                      {.primos = {2, 7, 101, 193, 257, 998244353},
                       .finos = finos,
                       .pocos = pocos,
                       .grados_swar = {1, 3, 9}});

    // 3. Generador aleatorio en frío.
    cuerpos_frios([](auto crea, const std::vector<int>& grados, Exponentes exps,
                     const char* n) { test_frio<decltype(crea())>(crea, grados, exps, n); },
                  {.primos64 = {2, 7, 97, 101, 193, 257, 449, 641, 7681, 65537, 998244353},
                   .grados64 = frios,
                   .exponentes64 = Exponentes::cortos,
                   .primos_gmp = {101, 193, 641, 998244353},
                   .pocos = pocos});

    return check::summary("test_fase9_ventana");
}
