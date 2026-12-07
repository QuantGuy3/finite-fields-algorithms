// test_fase9_powx.cpp — Fase 9: pow_mod con base x de izquierda a derecha.
//
// Poly::pow_mod(x, k, m) calcula ahora x^k mod m recorriendo los bits de k de
// mayor a menor: un cuadrado por bit y, si el bit es 1, un producto por x
// (un desplazamiento y una resta de un múltiplo de m) en lugar de un producto
// completo.  x^k mod m es único, así que el resultado debe ser el de siempre.
//
//   1. Oráculo independiente: x^k mod m multiplicando k veces por x.
//   2. Misma salida que una copia del pow_mod anterior (de derecha a izquierda)
//      con módulos aleatorios, no mónicos, x^n y x^n - 1, y exponentes en las
//      fronteras (n - 1, n, n + 1, 62-66, q, q^2 - 1, 2^90...), con la caché
//      FFT llena; también con exponente negativo y con un Reducer compartido.
//   3. Generador aleatorio en frío: sobre un cuerpo recién creado y con la
//      misma semilla, la versión nueva y la copia dejan igual el siguiente
//      rand_below y la caché FFT (vacía o no), en cuerpos con FFT de varias
//      capacidades (998244353, 65537, 12289, 7681, 641, 257, 193, 449, 577, 97)
//      y sin ella (2, 3, 7, 101, 2^61-1, 2^127-1), en Fp64, Fp (GMP), FpN2 y
//      extensiones.
#include "alcp/alcp.hpp"
#include "apoyo.hpp"
#include "apoyo_potencias.hpp"
#include "check.hpp"

#include <cstdio>
#include <vector>

using namespace alcp;
using namespace apoyo;

namespace {

// x^k mod m por definición: k productos por x.
template <class F>
Poly<F> pow_x_ingenuo(unsigned long k, const Poly<F>& m) {
    const F& K = m.field();
    const Poly<F> x = Poly<F>::variable(K);
    Poly<F> r = Poly<F>::one(K) % m;
    for (unsigned long i = 0; i < k; ++i) r = (r * x) % m;
    return r;
}

// Módulo de grado n: 0 = aleatorio (coeficiente principal cualquiera),
// 1 = aleatorio mónico, 2 = x^n (las potencias se anulan), 3 = x^n - 1.
template <class F>
Poly<F> modulo(const F& K, int n, int tipo) {
    using P = Poly<F>;
    switch (tipo) {
        case 0: return P::random(K, n);
        case 1: return P::random(K, n).monic();
        case 2: return P::monomial(K, static_cast<std::size_t>(n), K.one());
        default: return P::monomial(K, static_cast<std::size_t>(n), K.one()) - P::one(K);
    }
}

// Exponentes en las fronteras del algoritmo: alrededor del grado (prefijo que
// aún es un monomio), de 63-64 (primer producto de 64 coeficientes, el que
// pide la raíz de la FFT en frío) y de q.
template <class F>
std::vector<BigInt> exponentes(const F& K, int n, Exponentes exps) {
    const BigInt q = K.cardinality();
    std::vector<BigInt> v;
    for (long e : {0L, 1L, 2L, 3L, long(n) - 1, long(n), long(n) + 1, 2L * n, 31L, 32L, 33L, 61L, 62L,
                   63L, 64L, 65L, 66L, 95L, 126L, 127L, 128L, 129L, 1000L})
        v.push_back(BigInt(e));
    v.push_back(q);
    v.push_back(q + 2);
    if (exps == Exponentes::largos) {
        v.push_back(q * q - 1);
        v.push_back((BigInt(1) << 90) - 1);
        v.push_back(BigInt(1) << 90);
    }
    return v;
}

void detalle(const char* nombre, int n, int tipo, const BigInt& k) {
    std::printf("    caso: %s, grado %d, tipo %d, k = %s\n", nombre, n, tipo, k.get_str().c_str());
}

// ------------------------------------------------ 1. oráculo independiente
template <class F>
void test_ingenuo(const F& K, const char* nombre) {
    for (int n : {2, 3, 5, 8, 12})
        for (int tipo = 0; tipo < 4; ++tipo) {
            const Poly<F> m = modulo(K, n, tipo);
            for (unsigned long k : {0ul, 1ul, 2ul, 5ul, 11ul, 12ul, 13ul, 24ul, 63ul, 64ul, 100ul, 257ul}) {
                const bool ok = Poly<F>::pow_mod(Poly<F>::variable(K), BigInt(k), m) == pow_x_ingenuo(k, m);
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
    unsigned semilla = 7000;
    for (int n : grados)
        for (int tipo = 0; tipo < 4; ++tipo) {
            const P m = modulo(K, n, tipo);
            const P x = P::variable(K);
            const typename P::Reducer red(m);
            for (const BigInt& k : exponentes(K, n, exps)) {
                set_seed(++semilla);
                const P r1 = P::pow_mod(x, k, m);
                const BigInt t1 = rand_below(BigInt(1000000007));
                set_seed(semilla);
                const P r2 = pow_mod_anterior(x, k, m);
                const BigInt t2 = rand_below(BigInt(1000000007));
                bool ok = r1 == r2 && t1 == t2 && P::pow_mod(x, k, red) == r2;
                // Exponente negativo: x invertible módulo m si m(0) != 0.
                if (ok && k > 0 && k < 200 && !K.is_zero(m.coeff(0)))
                    ok = P::pow_mod(x, -k, m) == pow_mod_anterior(P::inv_mod(x, m), k, m);
                if (!ok) detalle(nombre, n, tipo, k);
                CHECK_MSG(ok, nombre);
            }
        }
}

// ------------------------------------------------ 3. generador en frío
template <class F, class Crea>
void test_frio(Crea crea, const std::vector<int>& grados, Exponentes exps, const char* nombre) {
    using P = Poly<F>;
    unsigned semilla = 100;
    std::vector<BigInt> ks;
    for (int n : grados)
        for (int tipo = 0; tipo < 4; ++tipo) {
            {
                set_seed(1);
                const F K0 = crea();
                ks = exponentes(K0, n, exps);
            }
            for (const BigInt& k : ks) {
                set_seed(++semilla);
                const F K1 = crea();
                const P m1 = modulo(K1, n, tipo);
                const P r1 = P::pow_mod(P::variable(K1), k, m1);
                const BigInt t1 = rand_below(BigInt(1000000007));
                const bool v1 = K1.fft_cache_.empty();

                set_seed(semilla);
                const F K2 = crea();
                const P m2 = modulo(K2, n, tipo);
                const P r2 = pow_mod_anterior(P::variable(K2), k, m2);
                const BigInt t2 = rand_below(BigInt(1000000007));
                const bool v2 = K2.fft_cache_.empty();

                const bool ok = r1 == r2 && t1 == t2 && v1 == v2;
                if (!ok) detalle(nombre, n, tipo, k);
                CHECK_MSG(ok, nombre);
            }
        }
}

}  // namespace

int main() {
    const BigInt m127 = (BigInt(1) << 127) - 1;
    const std::vector<int> finos{2, 3, 16, 31, 32, 33, 34, 48, 63, 64, 65, 66, 100};
    const std::vector<int> pocos{2, 5, 32, 33, 40, 65};

    // 1. Oráculo independiente.
    set_seed(20261110);
    {
        const Fp64 w2(2), w3(3), w101(101), wntt(998244353);
        test_ingenuo(w2, "ingenuo F_2");
        test_ingenuo(w3, "ingenuo F_3");
        test_ingenuo(w101, "ingenuo F_101");
        test_ingenuo(wntt, "ingenuo F_998244353");
        const Fp g101(BigInt(101));
        test_ingenuo(g101, "ingenuo F_101 (Fp GMP)");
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
                      {.primos = {2, 7, 101, 193, 257, 65537, 998244353},
                       .finos = finos,
                       .pocos = pocos,
                       .grados_swar = {2, 5, 33}});

    // 3. Generador aleatorio en frío.
    cuerpos_frios([](auto crea, const std::vector<int>& grados, Exponentes exps,
                     const char* n) { test_frio<decltype(crea())>(crea, grados, exps, n); },
                  {.primos64 = {2, 3, 7, 97, 101, 113, 193, 257, 449, 577, 641, 7681, 12289, 65537, 998244353},
                   .grados64 = finos,
                   .exponentes64 = Exponentes::largos,
                   .primos_gmp = {101, 193, 257, 641, 998244353},
                   .pocos = pocos});

    return check::summary("test_fase9_powx");
}
