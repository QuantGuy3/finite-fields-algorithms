// test_fase7_fpn.cpp — Fase 7, propuesta 3: cuerpo primo de dos palabras FpN2
// (include/alcp/fpn.hpp) frente a Fp (GMP).
//
// FpN2 debe ser INDISTINGUIBLE de Fp salvo en velocidad: mismos valores,
// mismas excepciones y mensajes, mismo consumo del generador aleatorio y
// mismo orden canónico.  Cada prueba hace la misma operación en los dos
// cuerpos y compara los resultados convertidos a BigInt.
//
//   1. Elementos: add/sub/neg/mul/inv/div/pow (exponentes negativos y grandes),
//      from_int (negativos, enormes, de 1 a 4 palabras), to_bigint/to_string,
//      con p de 63 y 64 bits (inv con la palabra alta nula), 65 bits, 100,
//      127 y 128 bits (hasta 2^128 - 159, el mayor primo de 128 bits) y primos
//      pequeños con NTT (el constructor admite cualquier primo impar < 2^128).
//   2. Límites: el menor primo > 2^j y el mayor < 2^(j+1) para j = 62..127, con
//      operandos extremos (todas las ramas de acarreo de la doble REDC).
//   3. Acumulador perezoso: contenidos arbitrarios de las 5 palabras (el
//      pliegue de la quinta da una o dos vueltas), cadenas de (p-1)^2 y
//      reduce_limbs (el desempaquetado de Kronecker) con 1 a 7 palabras.
//   4. Polinomios Poly<FpN2> frente a Poly<Fp>: mul (todos los algoritmos),
//      divmod (escolar y Newton), gcd/gcd_ext (clásico y half-GCD), pow_mod,
//      compose, inv_mod, factor/is_irreducible/distinct_degree/equal_degree/
//      radical con la misma semilla, y P::random / K.random.
//   5. FFT: p = 81·2^121 + 1 (128 bits, capacidad 121), 2^64 - 2^32 + 1
//      (64 bits, capacidad 32) y 998244353, 193, 257, 577: fft_base_root,
//      fft::tables, mul con FFT y el generador en frío (mismo rand_below
//      posterior y mismo estado de fft_cache_ que Fp).
//   6. Validación: p no primo (mismo mensaje que Fp), p = 2, p >= 2^128,
//      invertir 0, 0^k con k < 0, fits().
#include "alcp/alcp.hpp"
#include "apoyo.hpp"
#include "apoyo_fpn.hpp"
#include "check.hpp"

#include <cstdint>
#include <cstdio>
#include <exception>
#include <string>
#include <typeinfo>
#include <vector>

using namespace alcp;
using namespace apoyo;

namespace {

using Rng = RngRecortado;  // below() recorta los bits sobrantes de la palabra alta

using PG = Poly<Fp>;
using PF = Poly<FpN2>;

// Lo propio de FpN2 en las secciones 4 y 5 (comunes con la fase 11, en
// apoyo_fpn.hpp).
struct PerfilFpN2 {
    using Cuerpo = FpN2;
    using Generador = Rng;

    static std::string etiqueta(const BigInt& p) { return " (p = " + p.get_str() + ")"; }

    static std::vector<int> grados(Tamano tamano) { return grados_segun(tamano, {0, 1, 3, 20, 31, 33, 70, 140}, {600}); }
    static std::vector<int> grados_factor(Tamano) { return {1, 6, 13, 20}; }

    // Tamaños que en Fp cubren todas las ramas: sin raíz (20x20, L < 64;
    // 40x40 y 100x100, Kronecker), FFT usada (20x60 con p < 2^62; 20x200 con
    // la NTT multi-limb) y raíz pedida sin usarla (5x200 con la multi-limb).
    static Tamanos productos_en_frio() { return {{20, 20}, {40, 40}, {100, 100}, {20, 60}, {20, 200}, {5, 200}, {10, 150}}; }
    static Tamanos divisiones_en_frio() { return {{300, 140}}; }
};

// Primos de prueba (todos los rangos y formas especiales).
std::vector<BigInt> primos() {
    return {
        pot2(62) + 135,                    // el menor primo de 63 bits
        pot2(63) - 25,                     // el mayor primo de 63 bits
        pot2(64) - pot2(32) + 1,           // 64 bits, capacidad FFT 32
        pot2(64) - 59,                     // el mayor primo de 64 bits
        pot2(64) + 13,                     // 65 bits
        BigInt(43) * pot2(94) + 1,         // 100 bits, capacidad 94
        pot2(127) - 1,                     // primo de Mersenne
        pot2(127) + 29,                    // el menor primo de 128 bits
        BigInt(81) * pot2(121) + 1,        // 128 bits, capacidad 121
        pot2(128) - 159,                   // el mayor primo de 128 bits
        BigInt(3), BigInt(193), BigInt(257), BigInt(577), BigInt(998244353),
    };
}

// ---------------------------------------------------------------------------
// 1. Elementos
// ---------------------------------------------------------------------------
void test_elementos(const BigInt& p) {
    Fp G(p);
    FpN2 F(p);
    Rng R{static_cast<std::uint64_t>(mpz_get_ui(p.get_mpz_t())) * 31 + 7};
    const std::string tag = PerfilFpN2::etiqueta(p);
    const auto xs = operandos_de_prueba(p, {32, 63, 64, 65, 96, 127}, R);
    bool ok = true;
    for (std::size_t i = 0; i < xs.size() && ok; ++i) {
        const BigInt& x = xs[i];
        const BigInt& y = xs[(i * 7 + 3) % xs.size()];
        const auto a = F.from_int(x), b = F.from_int(y);
        ok = ok && aritmetica_igual(F, G, a, b, x, y);
        ok = ok && F.eq(a, b) == G.eq(x, y) && (a < b) == (x < y);
        ok = ok && ceros_e_inversos_iguales(F, G, a, b, x, y);
        // exponentes con signo, de 1 y de varias palabras
        const std::vector<BigInt> ks = {BigInt(0), BigInt(1), BigInt(2), BigInt(-1), BigInt(-3), p - 2, p - 1, p,
                                        p * p + 12345, R.bits(200) - pot2(199), -(p * p * 3)};
        ok = ok && potencias_iguales(F, G, a, x, ks);
        // from_int de enteros negativos, enormes y de 1 a 4 palabras
        const BigInt z = (R.below(p) - p * 3) * pot2(200) - 5;
        const std::vector<BigInt> ws = {z, BigInt(-z), x + p, x + p * 5, BigInt(-x), BigInt(-x - p * 7), R.bits(64), R.bits(128),
                                        R.bits(129), R.bits(192), R.bits(256), BigInt(-R.bits(256)), R.bits(257),
                                        pot2(128) - 1, pot2(256) - 1};
        ok = ok && from_int_igual(F, G, ws);
    }
    CHECK_MSG(ok, ("elementos de FpN2 = Fp" + tag).c_str());
    comprueba_from_i64(F, G,
                       {0LL, 1LL, -1LL, 7LL, -7LL, (1LL << 62), -(1LL << 62), (1LL << 62) + 135, -((1LL << 62) + 135),
                        9223372036854775807LL, -9223372036854775807LL - 1, -9223372036854775807LL,
                        static_cast<long long>(R.next()), static_cast<long long>(R.next())},
                       tag);
    comprueba_constantes(F, G, p, tag);
}

// ---------------------------------------------------------------------------
// 2. Límites de cada tamaño de p (ramas de acarreo de la doble REDC)
// ---------------------------------------------------------------------------
void test_limites() {
    bool ok = true;
    int n = 0;
    Rng R{777};
    for (unsigned j = 62; j <= 127 && ok; ++j) {
        BigInt lo = pot2(j), hi = pot2(j + 1);
        mpz_nextprime(lo.get_mpz_t(), lo.get_mpz_t());
        mpz_prevprime(hi.get_mpz_t(), hi.get_mpz_t());
        for (const BigInt& p : {lo, hi}) {
            FpN2 F(p);
            Fp G(p);
            std::vector<BigInt> xs = {BigInt(1), BigInt(2), p - 2, p - 1, (p + 1) / 2};
            for (int i = 0; i < 24; ++i) xs.push_back(R.below(p));
            for (const BigInt& x : xs) {
                for (const BigInt& y : xs) {
                    ok = ok && F.to_bigint(F.mul(F.from_int(x), F.from_int(y))) == G.mul(x, y);
                    ok = ok && F.to_bigint(F.add(F.from_int(x), F.from_int(y))) == G.add(x, y);
                }
                ok = ok && F.to_bigint(F.pow(F.from_int(x), p - 2)) == G.pow(x, p - 2);
                ok = ok && F.to_bigint(F.inv(F.from_int(x))) == G.inv(x);
            }
            ++n;
        }
    }
    CHECK_MSG(ok && n == 132, "doble REDC en los límites de cada tamaño de p (63-128 bits)");
}

// ---------------------------------------------------------------------------
// 3. Acumulador perezoso y reduce_limbs
// ---------------------------------------------------------------------------
BigInt valor_acc(const FpN2::Acc& s) {
    BigInt v = 0;
    for (int i = 4; i >= 0; --i) {
        BigInt w;
        mpz_import(w.get_mpz_t(), 1, -1, 8, 0, 0, &s.w[i]);
        v = (v << 64) + w;
    }
    return v;
}

void test_acumulador(const BigInt& p) {
    FpN2 F(p);
    Rng R{99 + static_cast<std::uint64_t>(mpz_get_ui(p.get_mpz_t()))};
    const std::string tag = PerfilFpN2::etiqueta(p);
    bool ok = true;
    const std::uint64_t M = ~std::uint64_t(0);
    // Contenidos arbitrarios: incluido todo unos (dos vueltas de pliegue).
    std::vector<FpN2::Acc> casos = {FpN2::Acc{{M, M, M, M, M}}, FpN2::Acc{{M, M, M, M, 1}}, FpN2::Acc{{0, 0, 0, 0, M}},
                                    FpN2::Acc{{M, M, M, M, 0}}, FpN2::Acc{{0, 0, 0, M, M}}, FpN2::Acc{{1, 0, 0, 0, 0}},
                                    FpN2::Acc{}};
    for (int i = 0; i < 300; ++i) casos.push_back(FpN2::Acc{{R.next(), R.next(), R.next(), R.next(), R.next() >> (i % 64)}});
    for (auto s : casos) {
        const BigInt v = valor_acc(s);
        ok = ok && F.to_bigint(F.acc_reduce(s)) == v % p;
    }
    // Cadenas de productos máximos (p-1)^2 y aleatorios con acarreos.
    for (int len : {1, 2, 3, 17, 100, 1000}) {
        FpN2::Acc s;
        F.acc_clear(s);
        BigInt exact = 0;
        for (int i = 0; i < len; ++i) {
            const BigInt x = (i % 3 == 0) ? p - 1 : R.below(p), y = (i % 2 == 0) ? p - 1 : R.below(p);
            F.acc_fma(s, F.from_int(x), F.from_int(y));
            exact += x * y;
        }
        ok = ok && valor_acc(s) == exact && F.to_bigint(F.acc_reduce(s)) == exact % p;
    }
    FpN2::Acc s;
    F.acc_set(s, F.from_int(p - 1));
    F.acc_fma(s, F.from_int(p - 1), F.from_int(p - 1));
    ok = ok && F.to_bigint(F.acc_reduce(s)) == (p - 1 + (p - 1) * (p - 1)) % p;
    // reduce_limbs con 1 a 7 palabras (más de 5: camino de GMP).
    for (std::size_t n = 1; n <= 7; ++n)
        for (int i = 0; i < 20; ++i) {
            std::vector<mp_limb_t> t(n);
            for (auto& w : t) w = (i == 0) ? M : R.next();
            if (i == 1) t.back() = 0;
            BigInt v;
            mpz_import(v.get_mpz_t(), n, -1, 8, 0, 0, t.data());
            ok = ok && F.to_bigint(F.reduce_limbs(t.data(), n)) == v % p;
        }
    CHECK_MSG(ok, ("acumulador perezoso y reduce_limbs" + tag).c_str());
}

// ---------------------------------------------------------------------------
// 4. Polinomios y 5. FFT: test_polinomios y test_fft (apoyo_fpn.hpp) con PerfilFpN2
// ---------------------------------------------------------------------------

// pow_mod en frío (consume el generador si algún producto tiene L >= 64).
void test_pow_mod_frio(const BigInt& p, unsigned long semilla) {
    const std::string tag = PerfilFpN2::etiqueta(p);
    Rng R{semilla};
    for (std::size_t n : {10u, 40u, 70u}) {
        const auto ai = rand_ints(R, p, n), mi = rand_ints(R, p, n + 1);
        set_seed(semilla);
        Fp G(p);
        const PG r = PG::pow_mod(PG::from_ints(G, ai), p * 5 + 1, PG::from_ints(G, mi));
        const bool vg = G.fft_cache_.empty();
        const BigInt sig = rand_below(pot2(64));
        set_seed(semilla);
        FpN2 F(p);
        const PF fr = PF::pow_mod(PF::from_ints(F, ai), p * 5 + 1, PF::from_ints(F, mi));
        CHECK_MSG(big(fr) == big(r) && vg == F.fft_cache_.empty() && rand_below(pot2(64)) == sig,
                  ("pow_mod en frío (valor, caché y generador)" + tag).c_str());
    }
}

// Fallo de la revisión (fase 7): producto con MulAlgo::FFT de longitud 1 a 3
// en frío.  Fp pide las tablas (y la raíz) también con longitud 1; FpN2 debe
// consumir el generador igual.
void test_fft_corto_frio(const BigInt& p, unsigned long semilla) {
    const std::string tag = PerfilFpN2::etiqueta(p);
    for (std::size_t na : {1u, 2u}) {
        for (std::size_t nb : {1u, 2u}) {
            Rng R{semilla + na * 3 + nb};
            const auto ai = rand_ints(R, p, na), bi = rand_ints(R, p, nb);
            set_seed(semilla);
            Fp G(p);
            const PG r = PG::from_ints(G, ai).mul(PG::from_ints(G, bi), MulAlgo::FFT);
            const bool vg = G.fft_cache_.empty();
            const BigInt sig = rand_below(pot2(64));
            set_seed(semilla);
            FpN2 F(p);
            const PF fr = PF::from_ints(F, ai).mul(PF::from_ints(F, bi), MulAlgo::FFT);
            CHECK_MSG(big(fr) == big(r) && vg == F.fft_cache_.empty() && rand_below(pot2(64)) == sig,
                      ("producto FFT corto en frío (valor, caché y generador)" + tag).c_str());
        }
    }
}

// ---------------------------------------------------------------------------
// 6. Validación
// ---------------------------------------------------------------------------
void test_validacion() {
    std::string mg, mf;
    const BigInt np = pot2(100) + 1;  // no primo (divisible por 17)
    CHECK(throws_exactly<std::invalid_argument>([&] { Fp G(np); }, &mg));
    CHECK(throws_exactly<std::invalid_argument>([&] { FpN2 F(np); }, &mf));
    CHECK_MSG(mg == mf, "mismo mensaje que Fp con p no primo");
    CHECK(throws_exactly<std::invalid_argument>([&] { FpN2 F(BigInt(1)); }, &mf));
    CHECK(throws_exactly<std::invalid_argument>([&] { Fp G(BigInt(1)); }, &mg) && mg == mf);
    CHECK(throws_exactly<std::invalid_argument>([&] { FpN2 F(BigInt(-7)); }, &mf));
    CHECK(throws_exactly<std::invalid_argument>([&] { Fp G(BigInt(-7)); }, &mg) && mg == mf);
    CHECK_THROWS(std::invalid_argument, FpN2(BigInt(2)));
    BigInt q = pot2(128);
    mpz_nextprime(q.get_mpz_t(), q.get_mpz_t());
    CHECK_THROWS(std::invalid_argument, FpN2(q));
    CHECK(!FpN2::fits(BigInt(0)) && !FpN2::fits(BigInt(-5)) && !FpN2::fits(pot2(62) - 1) && FpN2::fits(pot2(62)) &&
          FpN2::fits(pot2(128) - 1) && !FpN2::fits(pot2(128)));
    CHECK(!Fp64::fits(pot2(62)) && Fp64::fits(pot2(62) - 1));  // los rangos se tocan sin solaparse
    FpN2 F(pot2(127) - 1);
    Fp G(pot2(127) - 1);
    CHECK(throws_exactly<division_by_zero>([&] { (void)F.inv(F.zero()); }, &mf));
    CHECK(throws_exactly<division_by_zero>([&] { (void)G.inv(G.zero()); }, &mg) && mg == mf);
    CHECK_THROWS(division_by_zero, F.div(F.one(), F.zero()));
    CHECK(throws_exactly<division_by_zero>([&] { (void)F.pow(F.zero(), BigInt(-1)); }, &mf));
    CHECK(throws_exactly<division_by_zero>([&] { (void)G.pow(G.zero(), BigInt(-1)); }, &mg) && mg == mf);
    // Igualdad de cuerpos y polinomios de cuerpos distintos.
    FpN2 F2(pot2(127) - 1), F3(pot2(127) + 29);
    CHECK(F == F2 && !(F == F3) && same_field(F, F2) && !same_field(F, F3));
    const PF a = PF::variable(F), b = PF::variable(F2), c = PF::variable(F3);
    CHECK(a == b && !(a == c));
    CHECK_THROWS(std::invalid_argument, a + c);
    // Copias del cuerpo (el binding lo guarda en un std::variant).
    FpN2 copia = F;
    CHECK(copia == F && F.to_bigint(copia.mul(copia.from_int(BigInt(3)), copia.from_int(BigInt(5)))) == 15);
}

}  // namespace

int main() {
    for (const BigInt& p : primos()) {
        test_elementos(p);
        test_acumulador(p);
    }
    test_limites();
    unsigned long s = 1;
    for (const BigInt& p : primos()) {
        const Tamano tamano = (p == pot2(127) - 1 || p == pot2(128) - 159) ? Tamano::grande : Tamano::normal;
        test_polinomios<PerfilFpN2>(p, 100 + s, tamano);
        ++s;
    }
    for (const BigInt& p : std::vector<BigInt>{BigInt(81) * pot2(121) + 1, pot2(64) - pot2(32) + 1, BigInt(43) * pot2(94) + 1,
                            BigInt(998244353), BigInt(193), BigInt(257), BigInt(577), pot2(127) - 1, pot2(128) - 159}) {
        test_fft<PerfilFpN2>(p, 500 + s);
        test_pow_mod_frio(p, 600 + s);
        test_fft_corto_frio(p, 700 + s);
        ++s;
    }
    test_validacion();
    return check::summary("test_fase7_fpn");
}
