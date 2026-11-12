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
#include "check.hpp"

#include <cstdio>
#include <vector>

using namespace alcp;

namespace {

// ------------------------------------------------- copia del algoritmo anterior
// El pow_mod de las fases 4-8: cadena de cuadrados de derecha a izquierda, con
// los productos de la regla Auto (operator*) y un Reducer.
template <class F>
Poly<F> pow_mod_anterior(Poly<F> a, BigInt k, const Poly<F>& m) {
    const F& K = a.field();
    const typename Poly<F>::Reducer red(m);
    Poly<F> result = red.reduce(Poly<F>::one(K));
    a = a % m;
    while (k > 0) {
        if (mpz_odd_p(k.get_mpz_t())) result = red.reduce(result * a);
        k >>= 1;
        if (k > 0) a = red.reduce(a * a);
    }
    return result;
}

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
std::vector<BigInt> exponentes(const F& K, int n, bool largos) {
    const BigInt q = K.cardinality();
    std::vector<BigInt> v;
    for (long e : {0L, 1L, 2L, 3L, long(n) - 1, long(n), long(n) + 1, 2L * n, 31L, 32L, 33L, 61L, 62L,
                   63L, 64L, 65L, 66L, 95L, 126L, 127L, 128L, 129L, 1000L})
        v.push_back(BigInt(e));
    v.push_back(q);
    v.push_back(q + 2);
    if (largos) {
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
void test_caliente(const F& K, const std::vector<int>& grados, bool largos, const char* nombre) {
    using P = Poly<F>;
    if (fft::fft_exponent(K, 64) >= 0) (void)fft::tables(K, 6);  // saca la raíz: caché llena
    unsigned semilla = 7000;
    for (int n : grados)
        for (int tipo = 0; tipo < 4; ++tipo) {
            const P m = modulo(K, n, tipo);
            const P x = P::variable(K);
            const typename P::Reducer red(m);
            for (const BigInt& k : exponentes(K, n, largos)) {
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
void test_frio(Crea crea, const std::vector<int>& grados, bool largos, const char* nombre) {
    using P = Poly<F>;
    unsigned semilla = 100;
    std::vector<BigInt> ks;
    for (int n : grados)
        for (int tipo = 0; tipo < 4; ++tipo) {
            {
                set_seed(1);
                const F K0 = crea();
                ks = exponentes(K0, n, largos);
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
    const BigInt m61 = (BigInt(1) << 61) - 1, m127 = (BigInt(1) << 127) - 1;
    const BigInt gold = (BigInt(1) << 64) - (BigInt(1) << 32) + 1;  // 2^64 - 2^32 + 1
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
    {
        const Fp64 w2(2), w7(7), w101(101), w193(193), w257(257), w65537(65537), wntt(998244353), w61(m61);
        test_caliente(w2, finos, true, "caliente F_2");
        test_caliente(w7, finos, true, "caliente F_7");
        test_caliente(w101, finos, true, "caliente F_101");
        test_caliente(w193, finos, true, "caliente F_193");
        test_caliente(w257, finos, true, "caliente F_257");
        test_caliente(w65537, finos, true, "caliente F_65537");
        test_caliente(wntt, finos, true, "caliente F_998244353");
        test_caliente(w61, finos, true, "caliente F_(2^61-1)");
        const Fp g101(BigInt(101)), gntt(BigInt(998244353)), g127(m127);
        test_caliente(g101, pocos, false, "caliente F_101 (Fp GMP)");
        test_caliente(gntt, pocos, false, "caliente F_998244353 (Fp GMP)");
        test_caliente(g127, pocos, false, "caliente F_(2^127-1) (Fp GMP)");
        const FpN2 n127(m127), ngold(gold);
        test_caliente(n127, pocos, false, "caliente F_(2^127-1) (FpN2)");
        test_caliente(ngold, pocos, false, "caliente F_(2^64-2^32+1) (FpN2)");
        const Fq64 w9(Fp64(BigInt(3)), std::vector<BigInt>{1, 0, 1});
        test_caliente(w9, pocos, false, "caliente F_9");
        const Fq64 w961(BigInt(31), 2);
        test_caliente(w961, pocos, false, "caliente F_961");
        const FqTab t256(BigInt(256)), t2187(BigInt(3), 7);
        test_caliente(t256, pocos, false, "caliente F_256 (FqTab)");
        test_caliente(t2187, pocos, false, "caliente F_(3^7) (FqTab)");
        const FqSwar s330(BigInt(3), 30);
        test_caliente(s330, {2, 5, 33}, false, "caliente F_(3^30) (FqSwar)");
    }

    // 3. Generador aleatorio en frío.
    for (unsigned long p : {2ul, 3ul, 7ul, 97ul, 101ul, 113ul, 193ul, 257ul, 449ul, 577ul, 641ul, 7681ul, 12289ul,
                            65537ul, 998244353ul}) {
        const std::string nombre = "frío F_" + std::to_string(p) + " (Fp64)";
        test_frio<Fp64>([p] { return Fp64(p); }, finos, true, nombre.c_str());
    }
    test_frio<Fp64>([m61] { return Fp64(m61); }, finos, true, "frío F_(2^61-1) (Fp64)");
    for (unsigned long p : {101ul, 193ul, 257ul, 641ul, 998244353ul}) {
        const std::string nombre = "frío F_" + std::to_string(p) + " (Fp GMP)";
        test_frio<Fp>([p] { return Fp(BigInt(p)); }, pocos, false, nombre.c_str());
    }
    test_frio<Fp>([gold] { return Fp(gold); }, pocos, false, "frío F_(2^64-2^32+1) (Fp GMP)");
    test_frio<Fp>([m127] { return Fp(m127); }, pocos, false, "frío F_(2^127-1) (Fp GMP)");
    test_frio<FpN2>([gold] { return FpN2(gold); }, pocos, false, "frío F_(2^64-2^32+1) (FpN2)");
    test_frio<FpN2>([m127] { return FpN2(m127); }, pocos, false, "frío F_(2^127-1) (FpN2)");
    test_frio<Fq64>([] { return Fq64(Fp64(BigInt(3)), std::vector<BigInt>{1, 0, 1}); }, pocos, false, "frío F_9");
    test_frio<Fq64>([] { return Fq64(BigInt(31), 2); }, pocos, false, "frío F_961");
    test_frio<Fq64>([] { return Fq64(BigInt(193), 2); }, pocos, false, "frío F_(193^2)");
    test_frio<FqTab>([] { return FqTab(BigInt(256)); }, pocos, false, "frío F_256 (FqTab)");
    test_frio<FqTab>([] { return FqTab(BigInt(31), 2); }, pocos, false, "frío F_961 (FqTab)");

    return check::summary("test_fase9_powx");
}
