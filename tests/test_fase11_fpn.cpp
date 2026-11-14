// tests/test_fase11_fpn.cpp — FpN<3> y FpN<4> (fase 11): cuerpo primo de tres
// y cuatro palabras, para p de hasta 192 y 256 bits.
//
// Es el mismo contrato que tests/test_fase7_fpn.cpp comprueba para FpN<2>,
// aquí como plantilla sobre N: FpN<N> debe dar EXACTAMENTE lo mismo que Fp
// (GMP) con el mismo p, y consumir igual el generador aleatorio.
//
//   1. Elementos: todas las operaciones frente a Fp, con operandos extremos y
//      aleatorios, exponentes con signo y de varias palabras (ventana de 4
//      bits), from_int con enteros negativos y de 1 a 9 palabras, from_i64.
//   2. Límites: el menor y el mayor primo de cada número de bits del rango de
//      N (ramas de acarreo de la doble REDC y de la corrección final).
//   3. Acumulador perezoso: contenidos arbitrarios de las 2N + 1 palabras
//      (incluido todo unos), cadenas de productos máximos y reduce_limbs por
//      encima y por debajo de 2N + 1 palabras.  Los elementos se guardan en
//      forma de Montgomery (a·R, R = 2^(64·N)), así que un acumulador con el
//      entero v vale v·R^(-2) como elemento.
//   4. Polinomios: producto con cada algoritmo, división, mcd, mcd extendido,
//      potencias, factorización e irreducibilidad con la misma semilla, y el
//      mismo estado del generador al terminar.
//   5. FFT y generador en frío: raíz base, tablas, productos de la regla Auto
//      con la caché vacía, divmod/gcd/pow_mod en frío.
//   6. Validación: mismas excepciones y mensajes que Fp.
//
// Los primos cubren los dos extremos de cada rango, los de uso corriente
// (2^255 - 19, el r de BLS12-381, secp256k1, P-256, P-192, 2^130 - 5), primos
// y primos de la forma k·2^m + 1 con mucha capacidad FFT.  FpN<N> solo admite
// p de su rango natural (64·(N-1) < bits <= 64·N); test_limites recorre todos
// los valores de los bits libres de la palabra alta (de 0 a 63).
#include "alcp/alcp.hpp"
#include "check.hpp"

#include <cstdint>
#include <cstdio>
#include <exception>
#include <string>
#include <typeinfo>
#include <vector>

using namespace alcp;

namespace {

using PG = Poly<Fp>;

template <class Ex, class Fn>
bool throws_exactly(Fn&& f, std::string* msg = nullptr) {
    try {
        f();
    } catch (const std::exception& e) {
        if (msg) *msg = e.what();
        return typeid(e) == typeid(Ex);
    }
    return false;
}
#define CHECK_THROWS(Ex, expr) CHECK_MSG(throws_exactly<Ex>([&] { (void)(expr); }), "lanza " #Ex ": " #expr)

std::vector<BigInt> big(const PG& p) { return p.coeffs(); }
template <std::size_t N>
std::vector<BigInt> big(const Poly<FpN<N>>& p) {
    std::vector<BigInt> r;
    for (const auto& c : p.coeffs()) r.push_back(p.field().to_bigint(c));
    return r;
}

// Generador propio (independiente del de la librería).
struct Rng {
    std::uint64_t s;
    std::uint64_t next() {
        std::uint64_t z = (s += 0x9E3779B97F4A7C15ULL);
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
        return z ^ (z >> 31);
    }
    BigInt bits(unsigned n) {  // entero aleatorio de n bits como mucho
        BigInt r = 0;
        for (unsigned i = 0; i < n; i += 64) {
            const std::uint64_t x = next();
            BigInt w;
            mpz_import(w.get_mpz_t(), 1, -1, 8, 0, 0, &x);
            r = (r << 64) + w;
        }
        return r >> ((n + 63) / 64 * 64 - n);
    }
    BigInt below(const BigInt& n) { return bits(static_cast<unsigned>(bit_length(n)) + 64) % n; }
};

std::vector<BigInt> rand_ints(Rng& R, const BigInt& n, std::size_t len) {
    std::vector<BigInt> v;
    for (std::size_t i = 0; i < len; ++i) v.push_back(R.below(n));
    return v;
}

BigInt pot2(unsigned k) { return BigInt(1) << k; }
BigInt siguiente(BigInt x) {
    mpz_nextprime(x.get_mpz_t(), x.get_mpz_t());
    return x;
}
BigInt anterior(BigInt x) {
    mpz_prevprime(x.get_mpz_t(), x.get_mpz_t());
    return x;
}
// El menor primo de la forma k·2^m + 1 (capacidad FFT >= m).
BigInt primo_fft(unsigned m) {
    for (unsigned long k = 1;; k += 2) {
        const BigInt p = BigInt(k) * pot2(m) + 1;
        if (mpz_probab_prime_p(p.get_mpz_t(), 30)) return p;
    }
}

// Primos de prueba de cada N (todos los rangos y formas especiales).
template <std::size_t N>
std::vector<BigInt> primos() {
    std::vector<BigInt> v;
    if (N == 3) {
        v = {
            siguiente(pot2(128)),            // el menor primo de 129 bits
            pot2(130) - 5,                   // el de Poly1305
            primo_fft(150),                  // capacidad FFT >= 150
            pot2(192) - pot2(64) - 1,        // P-192
            anterior(pot2(192)),             // el mayor primo de 192 bits
            primo_fft(128),                  // 129-136 bits: casi toda la palabra alta libre
        };
    } else {
        v = {
            siguiente(pot2(192)),                                  // el menor primo de 193 bits
            primo_fft(220),                                        // capacidad FFT >= 220
            pot2(255) - 19,                                        // Curve25519
            BigInt("52435875175126190479447740508185965837690552500527637822603658699938581184513"),  // r de BLS12-381 (capacidad 32)
            pot2(256) - pot2(224) + pot2(192) + pot2(96) - 1,      // P-256
            pot2(256) - pot2(32) - 977,                            // secp256k1
            anterior(pot2(256)),                                   // el mayor primo de 256 bits
            primo_fft(192),                                        // 193-200 bits: casi toda la palabra alta libre
        };
    }
    return v;
}

// ---------------------------------------------------------------------------
// 1. Elementos
// ---------------------------------------------------------------------------
template <std::size_t N>
void test_elementos(const BigInt& p) {
    Fp G(p);
    FpN<N> F(p);
    Rng R{static_cast<std::uint64_t>(mpz_get_ui(p.get_mpz_t())) * 31 + 7 + N};
    const std::string tag = " (N = " + std::to_string(N) + ", p = " + p.get_str() + ")";
    // Operandos extremos y aleatorios.
    std::vector<BigInt> xs = {BigInt(0), BigInt(1), BigInt(2) % p, p - 2, p - 1, (p - 1) / 2, (p + 1) / 2};
    for (unsigned k : {32u, 63u, 64u, 65u, 127u, 128u, 129u, 191u, 192u, 193u, 255u})
        if (bit_length(p) > k) xs.push_back(pot2(k) % p), xs.push_back((pot2(k) - 1) % p);
    for (int i = 0; i < 300; ++i) xs.push_back(R.below(p));
    bool ok = true;
    for (std::size_t i = 0; i < xs.size() && ok; ++i) {
        const BigInt& x = xs[i];
        const BigInt& y = xs[(i * 7 + 3) % xs.size()];
        const auto a = F.from_int(x), b = F.from_int(y);
        ok = ok && F.to_bigint(a) == x && F.to_string(a) == G.to_string(x);
        ok = ok && F.to_bigint(F.add(a, b)) == G.add(x, y);
        ok = ok && F.to_bigint(F.sub(a, b)) == G.sub(x, y) && F.to_bigint(F.sub(b, a)) == G.sub(y, x);
        ok = ok && F.to_bigint(F.neg(a)) == G.neg(x);
        ok = ok && F.to_bigint(F.mul(a, b)) == G.mul(x, y) && F.to_bigint(F.mul(a, a)) == G.mul(x, x);
        ok = ok && F.eq(a, b) == G.eq(x, y) && F.menor(a, b) == (x < y) && (a == b) == (x == y);
        ok = ok && F.is_zero(a) == G.is_zero(x) && F.is_one(a) == G.is_one(x);
        if (y != 0) {
            ok = ok && F.to_bigint(F.inv(b)) == G.inv(y);
            ok = ok && F.to_bigint(F.div(a, b)) == G.div(x, y);
        }
        // Exponentes con signo, de una palabra (binario) y de varias (ventana
        // de 4 bits, con dígitos nulos y con todos los dígitos a 15).
        for (const BigInt& k : std::vector<BigInt>{BigInt(0), BigInt(1), BigInt(2), BigInt(15), BigInt(16), BigInt(-1), BigInt(-3),
                                pot2(64) - 1, pot2(64), pot2(64) + 1, pot2(200), pot2(260) - 1, p - 2, p - 1, p,
                                p * p + 12345, R.bits(300) - pot2(299), -(p * p * 3)}) {
            if (x != 0 || k >= 0) ok = ok && F.to_bigint(F.pow(a, k)) == G.pow(x, k);
        }
        // from_int de enteros negativos, enormes y de 1 a 9 palabras.
        const BigInt z = (R.below(p) - p * 3) * pot2(400) - 5;
        for (const BigInt& w : std::vector<BigInt>{z, BigInt(-z), x + p, x + p * 5, BigInt(-x), BigInt(-x - p * 7), R.bits(64), R.bits(128),
                                R.bits(129), R.bits(192), R.bits(256), BigInt(-R.bits(256)), R.bits(257), R.bits(384),
                                R.bits(385), R.bits(512), R.bits(513), R.bits(576), pot2(192) - 1, pot2(256) - 1,
                                pot2(384) - 1, pot2(512) - 1})
            ok = ok && F.to_bigint(F.from_int(w)) == G.from_int(w);
    }
    CHECK_MSG(ok, ("elementos de FpN = Fp" + tag).c_str());
    // from_i64 (conversión directa del binding) = from_int, también en los bordes.
    bool oki = true;
    for (long long v : {0LL, 1LL, -1LL, 7LL, -7LL, (1LL << 62), -(1LL << 62), 9223372036854775807LL,
                        -9223372036854775807LL - 1, -9223372036854775807LL, static_cast<long long>(R.next()),
                        static_cast<long long>(R.next())}) {
        BigInt b;
        const std::uint64_t mag = v >= 0 ? static_cast<std::uint64_t>(v) : 0ULL - static_cast<std::uint64_t>(v);
        mpz_import(b.get_mpz_t(), 1, -1, 8, 0, 0, &mag);
        if (v < 0) b = -b;
        oki = oki && F.from_i64(v) == F.from_int(b) && F.to_bigint(F.from_i64(v)) == G.from_int(b);
    }
    CHECK_MSG(oki, ("from_i64" + tag).c_str());
    CHECK(F.to_bigint(F.pow(F.zero(), BigInt(0))) == 1);
    CHECK(F.is_zero(F.pow(F.zero(), BigInt(5))));
    CHECK(F.is_one(F.one()) && F.is_zero(F.zero()) && F.eq(F.one(), F.one()));
    CHECK(F.cardinality() == p && F.characteristic() == p);
    CHECK_MSG(F.fft_capacity() == G.fft_capacity(), ("fft_capacity" + tag).c_str());
    const auto tres = F.from_int(BigInt(3));
    CHECK(F.pth_root(tres) == tres);
    // canonico: las palabras del representante en [0, p).
    const auto can = F.canonico(F.from_int(p - 2));
    BigInt cb;
    mpz_import(cb.get_mpz_t(), N, -1, 8, 0, 0, can.w);
    CHECK_MSG(cb == p - 2 && F.is_zero(F.canonico(F.zero())), ("canonico" + tag).c_str());
}

// ---------------------------------------------------------------------------
// 2. Límites de cada tamaño de p (ramas de acarreo de la doble REDC)
// ---------------------------------------------------------------------------
template <std::size_t N>
void test_limites() {
    bool ok = true;
    int n = 0;
    Rng R{777 + N};
    for (unsigned j = 64 * (N - 1); j < 64 * N && ok; ++j) {
        for (const BigInt& p : {siguiente(pot2(j)), anterior(pot2(j + 1))}) {
            FpN<N> F(p);
            Fp G(p);
            std::vector<BigInt> xs = {BigInt(1), BigInt(2), p - 2, p - 1, (p + 1) / 2};
            for (int i = 0; i < 16; ++i) xs.push_back(R.below(p));
            for (const BigInt& x : xs) {
                for (const BigInt& y : xs) {
                    const auto a = F.from_int(x), b = F.from_int(y);
                    ok = ok && F.to_bigint(F.mul(a, b)) == G.mul(x, y);
                    ok = ok && F.to_bigint(F.add(a, b)) == G.add(x, y);
                    ok = ok && F.to_bigint(F.sub(a, b)) == G.sub(x, y);
                }
                ok = ok && F.to_bigint(F.pow(F.from_int(x), p - 2)) == G.pow(x, p - 2);
                ok = ok && F.to_bigint(F.inv(F.from_int(x))) == G.inv(x);
            }
            ++n;
        }
    }
    CHECK_MSG(ok && n == 128, ("doble REDC en los límites de cada tamaño de p, N = " + std::to_string(N)).c_str());
}

// ---------------------------------------------------------------------------
// 3. Acumulador perezoso y reduce_limbs
// ---------------------------------------------------------------------------
template <std::size_t N>
BigInt valor_acc(const typename FpN<N>::Acc& s) {
    BigInt v = 0;
    for (std::size_t i = 2 * N + 1; i-- > 0;) {
        BigInt w;
        mpz_import(w.get_mpz_t(), 1, -1, 8, 0, 0, &s.w[i]);
        v = (v << 64) + w;
    }
    return v;
}

template <std::size_t N>
void test_acumulador(const BigInt& p) {
    using Acc = typename FpN<N>::Acc;
    FpN<N> F(p);
    Rng R{99 + static_cast<std::uint64_t>(mpz_get_ui(p.get_mpz_t())) + N};
    const std::string tag = " (N = " + std::to_string(N) + ", p = " + p.get_str() + ")";
    bool ok = true;
    const std::uint64_t M = ~std::uint64_t(0);
    const std::size_t W = 2 * N + 1;
    // El entero v del acumulador representa el elemento v·R^(-2).
    BigInt ri2;
    {
        const BigInt R2 = pot2(128 * N) % p;
        mpz_invert(ri2.get_mpz_t(), R2.get_mpz_t(), p.get_mpz_t());
    }
    // Contenidos arbitrarios: todo unos (dos vueltas de pliegue), solo la
    // palabra alta, solo la baja, y aleatorios con la palabra alta de 0 a 64 bits.
    std::vector<Acc> casos(6);
    for (std::size_t i = 0; i < W; ++i) casos[0].w[i] = M;
    for (std::size_t i = 0; i < W; ++i) casos[1].w[i] = i + 1 < W ? M : 1;
    casos[2].w[W - 1] = M;
    for (std::size_t i = 0; i + 1 < W; ++i) casos[3].w[i] = M;
    casos[4].w[0] = 1;
    for (int i = 0; i < 300; ++i) {
        Acc s;
        for (std::size_t j = 0; j < W; ++j) s.w[j] = R.next();
        s.w[W - 1] >>= (i % 64);
        if (i % 7 == 0) s.w[W - 1] = 0;
        casos.push_back(s);
    }
    for (auto s : casos) {
        const BigInt v = valor_acc<N>(s);
        ok = ok && F.to_bigint(F.acc_reduce(s)) == v % p * ri2 % p;
    }
    // Cadenas de productos máximos (p-1)^2 y aleatorios con acarreos.
    for (int len : {1, 2, 3, 5, 17, 100, 1000}) {
        Acc s;
        F.acc_clear(s);
        BigInt exact = 0, crudo = 0;
        for (int i = 0; i < len; ++i) {
            const BigInt x = (i % 3 == 0) ? p - 1 : R.below(p), y = (i % 2 == 0) ? p - 1 : R.below(p);
            const auto fx = F.from_int(x), fy = F.from_int(y);
            F.acc_fma(s, fx, fy);
            exact += x * y;
            // El entero acumulado es la suma exacta de los productos de palabras.
            BigInt wx, wy;
            mpz_import(wx.get_mpz_t(), N, -1, 8, 0, 0, fx.w);
            mpz_import(wy.get_mpz_t(), N, -1, 8, 0, 0, fy.w);
            crudo += wx * wy;
        }
        ok = ok && valor_acc<N>(s) == crudo && F.to_bigint(F.acc_reduce(s)) == exact % p;
    }
    // acc_fma sobre un acumulador con todas las palabras bajas a unos: el
    // acarreo de cada fila tiene que llegar a la palabra alta.
    {
        Acc s;
        for (std::size_t i = 0; i + 1 < W; ++i) s.w[i] = M;
        const BigInt antes = valor_acc<N>(s);
        typename FpN<N>::Elem ex, ey;  // palabras cualesquiera (todo unos)
        for (std::size_t i = 0; i < N; ++i) ex.w[i] = M, ey.w[i] = M;
        F.acc_fma(s, ex, ey);
        const BigInt m = pot2(64 * N) - 1;
        ok = ok && valor_acc<N>(s) == antes + m * m;
    }
    Acc s;
    F.acc_set(s, F.from_int(p - 1));
    F.acc_fma(s, F.from_int(p - 1), F.from_int(p - 1));
    ok = ok && F.to_bigint(F.acc_reduce(s)) == (p - 1 + (p - 1) * (p - 1)) % p;
    // reduce_limbs con 1 a 2N + 3 palabras (más de 2N + 1: camino de GMP).
    for (std::size_t n = 1; n <= W + 2; ++n)
        for (int i = 0; i < 20; ++i) {
            std::vector<mp_limb_t> t(n);
            for (auto& w : t) w = (i == 0) ? M : R.next();
            if (i == 1) t.back() = 0;
            BigInt v;
            mpz_import(v.get_mpz_t(), n, -1, 8, 0, 0, t.data());
            ok = ok && F.to_bigint(F.reduce_limbs(t.data(), n)) == v % p * ri2 % p;
        }
    CHECK_MSG(ok, ("acumulador perezoso y reduce_limbs" + tag).c_str());
}

// ---------------------------------------------------------------------------
// 4. Polinomios
// ---------------------------------------------------------------------------
template <class A, class B, std::size_t N>
bool mismos_factores(const A& fa, const B& fb, const FpN<N>& F) {
    bool ok = fa.factors.size() == fb.factors.size() && F.to_bigint(fb.leading) == fa.leading;
    for (std::size_t i = 0; ok && i < fa.factors.size(); ++i)
        ok = big(fb.factors[i].first) == big(fa.factors[i].first) && fb.factors[i].second == fa.factors[i].second;
    return ok;
}

template <std::size_t N>
void test_polinomios(const BigInt& p, unsigned long semilla, bool grande) {
    using PF = Poly<FpN<N>>;
    Fp G(p);
    FpN<N> F(p);
    Rng R{semilla};
    const std::string tag = " (N = " + std::to_string(N) + ", p = " + p.get_str() + ")";
    std::vector<int> grados = {0, 1, 3, 7, 20, 31, 33, 70, 140};
    if (grande) grados.push_back(600);
    for (int d : grados) {
        const auto ai = rand_ints(R, p, static_cast<std::size_t>(d) + 1);
        const auto bi = rand_ints(R, p, static_cast<std::size_t>(d / 2) + 2);
        PG a = PG::from_ints(G, ai), b = PG::from_ints(G, bi);
        PF fa = PF::from_ints(F, ai), fb = PF::from_ints(F, bi);
        CHECK_MSG(big(fa) == big(a), ("from_ints" + tag).c_str());
        for (MulAlgo al : {MulAlgo::Auto, MulAlgo::Schoolbook, MulAlgo::Karatsuba, MulAlgo::FFT, MulAlgo::Kronecker})
            CHECK_MSG(big(fa.mul(fb, al)) == big(a.mul(b, al)), ("mul" + tag).c_str());
        CHECK_MSG(big(fa * fa) == big(a * a), ("cuadrado" + tag).c_str());
        CHECK_MSG(big(fa + fb) == big(a + b) && big(fa - fb) == big(a - b) && big(fb - fa) == big(b - a),
                  ("suma/resta" + tag).c_str());
        CHECK_MSG(big(-fa) == big(-a), ("opuesto" + tag).c_str());
        if (!b.is_zero()) {
            auto [q, r] = a.divmod(b);
            auto [fq, fr] = fa.divmod(fb);
            auto [nq, nr] = fa.divmod_newton(fb);
            CHECK_MSG(big(fq) == big(q) && big(fr) == big(r) && big(nq) == big(q) && big(nr) == big(r),
                      ("divmod" + tag).c_str());
        }
        CHECK_MSG(big(PF::gcd(fa, fb)) == big(PG::gcd(a, b)), ("gcd" + tag).c_str());
        auto e = PG::gcd_ext(a, b);
        auto fe = PF::gcd_ext(fa, fb);
        CHECK_MSG(big(fe.g) == big(e.g) && big(fe.x) == big(e.x) && big(fe.y) == big(e.y), ("gcd_ext" + tag).c_str());
        CHECK_MSG(big(fa.derivative()) == big(a.derivative()) && big(fa.monic()) == big(a.monic()),
                  ("derivative/monic" + tag).c_str());
        const BigInt x0 = R.below(p);
        CHECK_MSG(F.to_bigint(fa.evaluate(F.from_int(x0))) == a.evaluate(G.from_int(x0)), ("evaluate" + tag).c_str());
        if (d <= 33) CHECK_MSG(big(fb.compose(fb)) == big(b.compose(b)), ("compose" + tag).c_str());
        if (b.degree() >= 1 && d <= 140) {
            const BigInt k = p * p + 12345;
            CHECK_MSG(big(PF::pow_mod(fa, k, fb)) == big(PG::pow_mod(a, k, b)), ("pow_mod" + tag).c_str());
            CHECK_MSG(big(PF::pow_mod(PF::variable(F), k, fb)) == big(PG::pow_mod(PG::variable(G), k, b)),
                      ("pow_mod con base x" + tag).c_str());
            CHECK_MSG(big(fb.pow(BigInt(3))) == big(b.pow(BigInt(3))), ("pow" + tag).c_str());
            const PG g = PG::gcd(a, b);
            if (g.degree() == 0) CHECK_MSG(big(PF::inv_mod(fa, fb)) == big(PG::inv_mod(a, b)), ("inv_mod" + tag).c_str());
        }
        CHECK_MSG(fa.to_string() == a.to_string(), ("to_string" + tag).c_str());
    }
    // Half-GCD, Kronecker y Newton (grados por encima de todos los umbrales).
    if (grande) {
        const auto ai = rand_ints(R, p, 1300), bi = rand_ints(R, p, 1100);
        PG a = PG::from_ints(G, ai), b = PG::from_ints(G, bi);
        PF fa = PF::from_ints(F, ai), fb = PF::from_ints(F, bi);
        auto e = PG::gcd_ext_classic(a, b);
        auto fe = PF::gcd_ext(fa, fb);
        CHECK_MSG(big(fe.g) == big(e.g) && big(fe.x) == big(e.x) && big(fe.y) == big(e.y),
                  ("gcd_ext con half-GCD" + tag).c_str());
        const PG c = a * b;
        const PF fc = fa * fb;
        CHECK_MSG(big(fc) == big(c), ("producto de Kronecker 1300x1100" + tag).c_str());
        CHECK_MSG(big(PF::gcd(fc, fa * fa)) == big(PG::gcd(c, a * a)), ("gcd de grado ~2600" + tag).c_str());
        auto [q, r] = (c * c).divmod(a);
        auto [fq, fr] = (fc * fc).divmod(fa);
        CHECK_MSG(big(fq) == big(q) && big(fr) == big(r), ("divmod de Newton" + tag).c_str());
        // FFT explícita con 4096 puntos (si el cuerpo la admite): desde ese
        // tamaño las dos transformadas directas van en hilos distintos.
        CHECK_MSG(big(fa.mul(fb, MulAlgo::FFT)) == big(c) && big(fa.mul(fa, MulAlgo::FFT)) == big(a * a),
                  ("producto FFT de 4096 puntos" + tag).c_str());
    }
    // Factorización e irreducibilidad, con la misma semilla en los dos cuerpos.
    for (int d : {1, 6, 13, 20, 40}) {
        if (d == 40 && !grande) continue;
        auto ci = rand_ints(R, p, static_cast<std::size_t>(d) + 1);
        ci.back() = 1;
        PG f = PG::from_ints(G, ci);
        f = f * f * PG::from_ints(G, rand_ints(R, p, 4));
        if (f.is_zero()) continue;
        PF ff = PF::from_ints(F, big(f));
        set_seed(semilla + 1);
        auto fac = f.factor();
        set_seed(semilla + 1);
        auto ffac = ff.factor();
        CHECK_MSG(mismos_factores(fac, ffac, F), ("factor (mismo orden canónico)" + tag).c_str());
        CHECK_MSG(ff.is_irreducible() == f.is_irreducible() && ff.is_squarefree() == f.is_squarefree(),
                  ("is_irreducible/is_squarefree" + tag).c_str());
        CHECK_MSG(big(ff.radical()) == big(f.radical()), ("radical" + tag).c_str());
        const PG rg = f.radical().monic();
        const PF rf = ff.radical().monic();
        const auto dg = rg.distinct_degree();
        const auto df = rf.distinct_degree();
        bool okd = dg.size() == df.size();
        for (std::size_t i = 0; okd && i < dg.size(); ++i) okd = dg[i].first == df[i].first && big(dg[i].second) == big(df[i].second);
        CHECK_MSG(okd, ("distinct_degree" + tag).c_str());
        for (std::size_t i = 0; okd && i < dg.size(); ++i) {
            set_seed(semilla + 5);
            const auto eg = dg[i].second.equal_degree(dg[i].first);
            set_seed(semilla + 5);
            const auto ef = df[i].second.equal_degree(df[i].first);
            bool oke = eg.size() == ef.size();
            for (std::size_t j = 0; oke && j < eg.size(); ++j) oke = big(eg[j]) == big(ef[j]);
            CHECK_MSG(oke, ("equal_degree" + tag).c_str());
        }
        for (const auto& [u, m] : fac.factors) {
            const PF fu = PF::from_ints(F, big(u));
            CHECK_MSG(ff.multiplicity(fu) == f.multiplicity(u) && fu.is_irreducible() == u.is_irreducible(),
                      ("multiplicity/is_irreducible de los factores" + tag).c_str());
        }
        // El generador queda en el mismo estado: el siguiente aleatorio coincide.
        set_seed(semilla + 2);
        (void)f.factor();
        const BigInt sig = rand_below(pot2(64));
        set_seed(semilla + 2);
        (void)ff.factor();
        CHECK_MSG(rand_below(pot2(64)) == sig, ("mismo consumo del generador en factor" + tag).c_str());
    }
    // P::random y K.random con la misma semilla.
    set_seed(semilla + 3);
    const PG rg = PG::random(G, 50);
    const BigInt rgx = G.random();
    const BigInt sig = rand_below(pot2(64));
    set_seed(semilla + 3);
    const PF rf = PF::random(F, 50);
    const BigInt rfx = F.to_bigint(F.random());
    CHECK_MSG(big(rf) == big(rg) && rfx == rgx && rand_below(pot2(64)) == sig, ("P::random y K.random" + tag).c_str());
}

// ---------------------------------------------------------------------------
// 5. FFT y generador en frío
// ---------------------------------------------------------------------------
template <std::size_t N>
void test_fft(const BigInt& p, unsigned long semilla) {
    using PF = Poly<FpN<N>>;
    const std::string tag = " (N = " + std::to_string(N) + ", p = " + p.get_str() + ")";
    Rng R{semilla};
    // 5a. fft_base_root y tablas en cuerpos nuevos con la misma semilla.
    {
        set_seed(semilla);
        Fp G(p);
        const BigInt raiz = G.fft_base_root();
        const BigInt sig = rand_below(pot2(64));
        set_seed(semilla);
        FpN<N> F(p);
        CHECK_MSG(F.to_bigint(F.fft_base_root()) == raiz, ("fft_base_root" + tag).c_str());
        CHECK_MSG(rand_below(pot2(64)) == sig, ("consumo del generador en fft_base_root" + tag).c_str());
        const unsigned long kmax = std::min<unsigned long>(G.fft_capacity(), 8);
        bool ok = true;
        for (unsigned long k = 0; k <= kmax; ++k) {
            const auto& tg = fft::tables(G, k);
            const auto& tf = fft::tables(F, k);
            ok = ok && tg.fwd.size() == tf.fwd.size() && G.to_bigint(tg.inv_n) == F.to_bigint(tf.inv_n);
            for (std::size_t i = 0; ok && i < tg.fwd.size(); ++i)
                ok = tg.fwd[i] == F.to_bigint(tf.fwd[i]) && tg.inv[i] == F.to_bigint(tf.inv[i]);
        }
        CHECK_MSG(ok, ("fft::tables" + tag).c_str());
        // dft / idft (fast.hpp) con la misma raíz.
        if (kmax >= 3) {
            const auto ai = rand_ints(R, p, 8);
            std::vector<typename FpN<N>::Elem> af;
            for (const auto& x : ai) af.push_back(F.from_int(x));
            const BigInt g = G.pow(raiz, pot2(static_cast<unsigned>(G.fft_capacity() - 3)));
            const auto dg = fast::dft(G, g, 3, ai);
            const auto df = fast::dft(F, F.from_int(g), 3, af);
            bool okd = dg.size() == df.size();
            for (std::size_t i = 0; okd && i < dg.size(); ++i) okd = dg[i] == F.to_bigint(df[i]);
            const auto vf = fast::idft(F, F.from_int(g), 3, df);
            for (std::size_t i = 0; okd && i < vf.size(); ++i) okd = F.to_bigint(vf[i]) == ai[i];
            CHECK_MSG(okd, ("fast::dft/idft" + tag).c_str());
        }
    }
    // 5b. Producto en frío con la regla Auto: FpN no usa la FFT, pero pide la
    // raíz exactamente cuando la pediría Poly<Fp>.  Tamaños que en Fp cubren
    // todas las ramas: sin raíz (20x20; 40x40 y 100x100, Kronecker), FFT usada
    // (20x60 con p < 2^62; 20x200 con la NTT multi-limb) y raíz pedida sin
    // usarla (5x200).
    int construidas = 0;
    for (auto [na, nb] : std::vector<std::pair<std::size_t, std::size_t>>{{20, 20}, {40, 40}, {100, 100}, {20, 60}, {20, 200}, {5, 200}, {10, 150}, {16, 49}, {8, 57}, {8, 121}, {8, 122}}) {
        const auto ai = rand_ints(R, p, na), bi = rand_ints(R, p, nb);
        set_seed(semilla + 10);
        Fp G(p);
        const PG c = PG::from_ints(G, ai).mul(PG::from_ints(G, bi), MulAlgo::Schoolbook);
        const bool vacia_g0 = G.fft_cache_.empty();
        const PG d = PG::from_ints(G, ai) * PG::from_ints(G, bi);
        const bool vacia_g = G.fft_cache_.empty();
        const BigInt sig = rand_below(pot2(64));
        set_seed(semilla + 10);
        FpN<N> F(p);
        const PF fc = PF::from_ints(F, ai).mul(PF::from_ints(F, bi), MulAlgo::Schoolbook);
        const bool vacia_f0 = F.fft_cache_.empty();
        const PF fd = PF::from_ints(F, ai) * PF::from_ints(F, bi);
        CHECK_MSG(big(fc) == big(c) && big(fd) == big(d), ("producto en frío" + tag).c_str());
        CHECK_MSG(vacia_g0 && vacia_f0 && vacia_g == F.fft_cache_.empty(), ("estado de fft_cache_ en frío" + tag).c_str());
        CHECK_MSG(rand_below(pot2(64)) == sig, ("consumo del generador en mul en frío" + tag).c_str());
        construidas += vacia_g ? 0 : 1;
        // Con la caché ya llena, mul con FFT explícita (si cabe) da lo mismo.
        CHECK_MSG(big(PF::from_ints(F, ai).mul(PF::from_ints(F, bi), MulAlgo::FFT)) ==
                      big(PG::from_ints(G, ai).mul(PG::from_ints(G, bi), MulAlgo::FFT)),
                  ("mul con FFT" + tag).c_str());
    }
    if (Fp(p).fft_capacity() >= 8) CHECK_MSG(construidas > 0, ("algún producto en frío construye las tablas" + tag).c_str());
    // 5c. Rutas «sin generador» en frío: divmod, gcd, gcd_ext no construyen
    // tablas que Fp no construya.
    for (auto [na, nb] : std::vector<std::pair<std::size_t, std::size_t>>{{300, 140}, {90, 60}, {40, 12}}) {
        const auto ai = rand_ints(R, p, na), bi = rand_ints(R, p, nb);
        set_seed(semilla + 20);
        Fp G(p);
        const PG a = PG::from_ints(G, ai), b = PG::from_ints(G, bi);
        auto [q, r] = a.divmod(b);
        const PG g = PG::gcd(a, b);
        auto e = PG::gcd_ext(a, b);
        const bool vacia_g = G.fft_cache_.empty();
        const BigInt sig = rand_below(pot2(64));
        set_seed(semilla + 20);
        FpN<N> F(p);
        const PF fa = PF::from_ints(F, ai), fb = PF::from_ints(F, bi);
        auto [fq, fr] = fa.divmod(fb);
        const PF fg = PF::gcd(fa, fb);
        auto fe = PF::gcd_ext(fa, fb);
        const bool vacia_f = F.fft_cache_.empty();
        CHECK_MSG(big(fq) == big(q) && big(fr) == big(r) && big(fg) == big(g) && big(fe.g) == big(e.g) &&
                      big(fe.x) == big(e.x) && big(fe.y) == big(e.y),
                  ("divmod/gcd/gcd_ext en frío" + tag).c_str());
        CHECK_MSG(vacia_g == vacia_f, ("fft_cache_ tras divmod/gcd en frío" + tag).c_str());
        CHECK_MSG(rand_below(pot2(64)) == sig, ("consumo del generador en divmod/gcd en frío" + tag).c_str());
    }
}

// pow_mod, factor e is_irreducible en frío: mismo valor, misma caché y mismo
// generador que Fp con un cuerpo recién creado.
template <std::size_t N>
void test_frio(const BigInt& p, unsigned long semilla) {
    using PF = Poly<FpN<N>>;
    const std::string tag = " (N = " + std::to_string(N) + ", p = " + p.get_str() + ")";
    Rng R{semilla};
    for (std::size_t n : {3u, 10u, 31u, 32u, 33u, 40u, 70u}) {
        const auto ai = rand_ints(R, p, n), mi = rand_ints(R, p, n + 1);
        for (int base_x = 0; base_x < 2; ++base_x) {
            set_seed(semilla);
            Fp G(p);
            const PG r = PG::pow_mod(base_x ? PG::variable(G) : PG::from_ints(G, ai), p * 5 + 1, PG::from_ints(G, mi));
            const bool vg = G.fft_cache_.empty();
            const BigInt sig = rand_below(pot2(64));
            set_seed(semilla);
            FpN<N> F(p);
            const PF fr = PF::pow_mod(base_x ? PF::variable(F) : PF::from_ints(F, ai), p * 5 + 1, PF::from_ints(F, mi));
            CHECK_MSG(big(fr) == big(r) && vg == F.fft_cache_.empty() && rand_below(pot2(64)) == sig,
                      ("pow_mod en frío (valor, caché y generador)" + tag).c_str());
        }
    }
    for (std::size_t n : {5u, 12u, 24u, 36u, 70u}) {
        auto ci = rand_ints(R, p, n + 1);
        ci.back() = 1;
        set_seed(semilla + 1);
        Fp G(p);
        const PG f = PG::from_ints(G, ci);
        const bool irr = f.is_irreducible();
        const auto fac = f.factor();
        const bool vg = G.fft_cache_.empty();
        const BigInt sig = rand_below(pot2(64));
        set_seed(semilla + 1);
        FpN<N> F(p);
        const PF ff = PF::from_ints(F, ci);
        const bool firr = ff.is_irreducible();
        const auto ffac = ff.factor();
        CHECK_MSG(irr == firr && mismos_factores(fac, ffac, F) && vg == F.fft_cache_.empty() && rand_below(pot2(64)) == sig,
                  ("is_irreducible y factor en frío (valor, caché y generador)" + tag).c_str());
    }
}

// Producto con MulAlgo::FFT de longitud 1 a 3 en frío: Fp pide las tablas (y
// la raíz) también con longitud 1; FpN debe consumir el generador igual.
template <std::size_t N>
void test_fft_corto_frio(const BigInt& p, unsigned long semilla) {
    using PF = Poly<FpN<N>>;
    const std::string tag = " (N = " + std::to_string(N) + ", p = " + p.get_str() + ")";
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
            FpN<N> F(p);
            const PF fr = PF::from_ints(F, ai).mul(PF::from_ints(F, bi), MulAlgo::FFT);
            CHECK_MSG(big(fr) == big(r) && vg == F.fft_cache_.empty() && rand_below(pot2(64)) == sig,
                      ("producto FFT corto en frío (valor, caché y generador)" + tag).c_str());
        }
    }
}

// ---------------------------------------------------------------------------
// 6. Validación
// ---------------------------------------------------------------------------
template <std::size_t N>
void test_validacion() {
    using FN = FpN<N>;
    using PF = Poly<FN>;
    std::string mg, mf;
    const BigInt np = pot2(100) + 1;  // no primo (divisible por 17)
    CHECK(throws_exactly<std::invalid_argument>([&] { Fp G(np); }, &mg));
    CHECK(throws_exactly<std::invalid_argument>([&] { FN F(np); }, &mf));
    CHECK_MSG(mg == mf, "mismo mensaje que Fp con p no primo");
    CHECK(throws_exactly<std::invalid_argument>([&] { FN F(BigInt(1)); }, &mf));
    CHECK(throws_exactly<std::invalid_argument>([&] { Fp G(BigInt(1)); }, &mg) && mg == mf);
    CHECK(throws_exactly<std::invalid_argument>([&] { FN F(BigInt(-7)); }, &mf));
    CHECK(throws_exactly<std::invalid_argument>([&] { Fp G(BigInt(-7)); }, &mg) && mg == mf);
    CHECK_THROWS(std::invalid_argument, FN(BigInt(2)));
    CHECK_THROWS(std::invalid_argument, FN(BigInt(998244353)));
    CHECK_THROWS(std::invalid_argument, FN(anterior(pot2(64 * (N - 1)))));  // un bit por debajo del rango
    CHECK_THROWS(std::invalid_argument, FN(siguiente(pot2(64 * N))));       // un bit por encima
    const unsigned lo = 64 * (N - 1), hi = 64 * N;
    CHECK(!FN::fits(BigInt(0)) && !FN::fits(BigInt(-5)) && !FN::fits(pot2(lo) - 1) && FN::fits(pot2(lo)) &&
          FN::fits(pot2(hi) - 1) && !FN::fits(pot2(hi)));
    const BigInt p = anterior(pot2(hi)), p2 = siguiente(pot2(lo));
    FN F(p);
    Fp G(p);
    CHECK(throws_exactly<division_by_zero>([&] { (void)F.inv(F.zero()); }, &mf));
    CHECK(throws_exactly<division_by_zero>([&] { (void)G.inv(G.zero()); }, &mg) && mg == mf);
    CHECK_THROWS(division_by_zero, F.div(F.one(), F.zero()));
    CHECK(throws_exactly<division_by_zero>([&] { (void)F.pow(F.zero(), BigInt(-1)); }, &mf));
    CHECK(throws_exactly<division_by_zero>([&] { (void)G.pow(G.zero(), BigInt(-1)); }, &mg) && mg == mf);
    // Igualdad de cuerpos y polinomios de cuerpos distintos.
    FN F2(p), F3(p2);
    CHECK(F == F2 && !(F == F3) && same_field(F, F2) && !same_field(F, F3));
    const PF a = PF::variable(F), b = PF::variable(F2), c = PF::variable(F3);
    CHECK(a == b && !(a == c));
    CHECK_THROWS(std::invalid_argument, a + c);
    // Copias del cuerpo (el binding lo guarda en un std::variant).
    FN copia = F;
    CHECK(copia == F && F.to_bigint(copia.mul(copia.from_int(BigInt(3)), copia.from_int(BigInt(5)))) == 15);
}

template <std::size_t N>
void todo() {
    const auto ps = primos<N>();
    for (const BigInt& p : ps) {
        test_elementos<N>(p);
        test_acumulador<N>(p);
    }
    test_limites<N>();
    unsigned long s = 1000 * N;
    for (std::size_t i = 0; i < ps.size(); ++i) {
        // «grande» (grados 600-2600): el mayor primo del rango y uno con FFT.
        const bool grande = (N == 3) ? (i == 2 || i == 4 || i == 5) : (i == 3 || i == 6 || i == 7);
        test_polinomios<N>(ps[i], 100 + s, grande);
        ++s;
    }
    for (const BigInt& p : ps) {
        test_fft<N>(p, 500 + s);
        test_frio<N>(p, 600 + s);
        test_fft_corto_frio<N>(p, 700 + s);
        ++s;
    }
    test_validacion<N>();
}

// La FFT genérica también la usa FpN<2> (MulAlgo::FFT explícito): el bucle de
// mariposas sin divisiones y las dos transformadas en paralelo desde 4096
// puntos tienen que dar lo mismo que Fp con su NTT multi-limb.
void test_fft_fpn2() {
    Rng R{4242};
    for (const BigInt& p : std::vector<BigInt>{BigInt(pot2(64) - pot2(32) + 1), BigInt(BigInt(81) * pot2(121) + 1)}) {
        Fp G(p);
        FpN2 F(p);
        for (auto [na, nb] : std::vector<std::pair<std::size_t, std::size_t>>{{3, 2}, {40, 25}, {700, 300}, {1300, 1100}, {2500, 2000}}) {
            const auto ai = rand_ints(R, p, na), bi = rand_ints(R, p, nb);
            const PG a = PG::from_ints(G, ai), b = PG::from_ints(G, bi);
            const Poly<FpN2> fa = Poly<FpN2>::from_ints(F, ai), fb = Poly<FpN2>::from_ints(F, bi);
            std::vector<BigInt> r1, r2;
            for (const auto& x : fa.mul(fb, MulAlgo::FFT).coeffs()) r1.push_back(F.to_bigint(x));
            for (const auto& x : fa.mul(fa, MulAlgo::FFT).coeffs()) r2.push_back(F.to_bigint(x));
            CHECK_MSG(r1 == a.mul(b, MulAlgo::FFT).coeffs() && r2 == a.mul(a, MulAlgo::FFT).coeffs(),
                      ("FFT genérica de FpN<2>, p = " + p.get_str()).c_str());
        }
    }
}

}  // namespace

int main() {
    todo<3>();
    todo<4>();
    test_fft_fpn2();
    return check::summary("test_fase11_fpn");
}
