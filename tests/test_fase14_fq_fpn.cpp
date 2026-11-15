// test_fase14_fq_fpn.cpp — Fase 14: extensiones F_(p^n) sobre los cuerpos
// primos de palabras fijas, FqT<FpN<2>>, FqT<FpN<3>> y FqT<FpN<4>>.
//
// FqT<Base> es la plantilla de siempre (Fq = FqT<Fp>, Fq64 = FqT<Fp64>); hasta
// ahora con p >= 2^62 solo existía Fq, con coeficientes GMP.  Sobre FpN los
// coeficientes no reservan memoria y, con N = 3 y 4, van en forma de
// Montgomery.  El contrato es el mismo que el de Fq64 frente a Fq: FqT<FpN<N>>
// debe dar EXACTAMENTE lo mismo que Fq con el mismo p y el mismo módulo, y
// consumir igual el generador aleatorio.
//
//   1. Construcción: FqT<FpN>(p, n) y FqT<FpN>(q) eligen el mismo módulo
//      aleatorio que Fq y dejan el generador en el mismo estado; también la
//      raíz base de la FFT.
//   2. Elementos: índices, suma, resta, opuesto, producto, inverso, división,
//      potencias (también negativas), raíz p-ésima, from_int, from_vector,
//      to_string y el orden canónico de los elementos (menor, que con N = 3 y 4
//      no puede salir de comparar palabras).
//   3. Polinomios: producto con cada algoritmo (incluido Kronecker, cuyo
//      desempaquetado reduce cada hueco con el acumulador del cuerpo base),
//      división, mcd, mcd extendido, potencias modulares, irreducibilidad y
//      factorización con la misma semilla (mismos factores, en el mismo orden,
//      y mismo estado del generador).
//   4. Generador en frío: con un cuerpo recién creado, los productos de la
//      regla Auto piden la raíz de la FFT cuando la pide Fq.
#include "alcp/alcp.hpp"
#include "check.hpp"

#include <cstdint>
#include <cstdio>
#include <string>
#include <vector>

using namespace alcp;

namespace {

template <class K>
std::vector<BigInt> big(const Poly<K>& p) {
    std::vector<BigInt> r;
    for (const auto& c : p.coeffs()) r.push_back(p.field().to_index(c));
    return r;
}

template <class K>
bool menor_elem(const K& F, const typename K::Elem& a, const typename K::Elem& b) {
    if constexpr (requires { F.menor(a, b); }) return F.menor(a, b);
    else return a < b;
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
    BigInt below(const BigInt& n) {
        BigInt r = 0;
        for (std::size_t i = 0; i < bit_length(n) + 64; i += 64) {
            const std::uint64_t x = next();
            BigInt w;
            mpz_import(w.get_mpz_t(), 1, -1, 8, 0, 0, &x);
            r = (r << 64) + w;
        }
        return r % n;
    }
};

std::vector<BigInt> rand_ints(Rng& R, const BigInt& n, std::size_t len) {
    std::vector<BigInt> v;
    for (std::size_t i = 0; i < len; ++i) v.push_back(R.below(n));
    return v;
}

template <class K>
std::vector<typename K::Elem> conv(const K& F, const std::vector<BigInt>& v) {
    std::vector<typename K::Elem> e;
    for (const auto& x : v) e.push_back(F.from_index(x));
    return e;
}

template <class BaseN>
void test_extension(const BigInt& p, unsigned long n, unsigned long semilla, bool grande, const char* nombre) {
    using FN = FqT<BaseN>;
    using PG = Poly<Fq>;
    using PF = Poly<FN>;
    const std::string tag = std::string(" (") + nombre + ", grado " + std::to_string(n) + ")";

    // 1. Construcción con módulo aleatorio: mismo módulo y mismo generador.
    set_seed(semilla);
    Fq G(p, n);
    const BigInt t_g = rand_below(BigInt(1000000007));
    set_seed(semilla);
    FN F(p, n);
    const BigInt t_f = rand_below(BigInt(1000000007));
    CHECK_MSG(F.modulus() == G.modulus() && t_g == t_f, ("FqT<FpN>(p, n) = Fq(p, n) y mismo generador" + tag).c_str());
    CHECK_MSG(F.cardinality() == G.cardinality() && F.extension_degree() == G.extension_degree() &&
                  F.characteristic() == G.characteristic() && F.fft_capacity() == G.fft_capacity(),
              ("datos del cuerpo" + tag).c_str());
    {
        FN F2(BaseN(p), G.modulus());
        CHECK_MSG(F2 == F && same_field(F, F2), ("construcción con módulo dado" + tag).c_str());
    }

    // 2. Elementos.
    Rng R{semilla * 7919 + n};
    const BigInt q = G.cardinality();
    bool ok = true;
    for (int it = 0; it < 60 && ok; ++it) {
        const BigInt x = (it == 0) ? BigInt(0) : (it == 1) ? BigInt(1) : (it == 2) ? BigInt(q - 1) : R.below(q);
        const BigInt y = (it == 3) ? BigInt(p - 1) : R.below(q);
        const auto a = F.from_index(x), b = F.from_index(y);
        const auto ga = G.from_index(x), gb = G.from_index(y);
        ok = ok && F.to_index(a) == x;
        ok = ok && F.to_index(F.add(a, b)) == G.to_index(G.add(ga, gb));
        ok = ok && F.to_index(F.sub(a, b)) == G.to_index(G.sub(ga, gb));
        ok = ok && F.to_index(F.neg(a)) == G.to_index(G.neg(ga));
        ok = ok && F.to_index(F.mul(a, b)) == G.to_index(G.mul(ga, gb));
        ok = ok && F.to_index(F.mul(a, a)) == G.to_index(G.mul(ga, ga));
        ok = ok && F.to_string(a) == G.to_string(ga);
        ok = ok && F.eq(a, b) == G.eq(ga, gb) && F.is_zero(a) == G.is_zero(ga) && F.is_one(a) == G.is_one(ga);
        ok = ok && menor_elem(F, a, b) == (ga < gb) && menor_elem(F, b, a) == (gb < ga) && !menor_elem(F, a, a);
        if (y != 0) {
            ok = ok && F.to_index(F.inv(b)) == G.to_index(G.inv(gb));
            ok = ok && F.to_index(F.div(a, b)) == G.to_index(G.div(ga, gb));
            ok = ok && F.to_index(F.pow(b, BigInt(-3))) == G.to_index(G.pow(gb, BigInt(-3)));
        }
        ok = ok && F.to_index(F.pow(a, BigInt(5))) == G.to_index(G.pow(ga, BigInt(5)));
        if (it < 6) {
            ok = ok && F.to_index(F.pow(a, p + 2)) == G.to_index(G.pow(ga, p + 2));
            ok = ok && F.to_index(F.pth_root(a)) == G.to_index(G.pth_root(ga));
        }
        ok = ok && F.to_index(F.from_int(x)) == G.to_index(G.from_int(x));
        std::vector<BigInt> v = rand_ints(R, p * 5, n + 3);
        v[0] -= p * 2;
        ok = ok && F.to_index(F.from_vector(v)) == G.to_index(G.from_vector(v));
    }
    CHECK_MSG(ok, ("elementos de FqT<FpN> = Fq" + tag).c_str());
    CHECK(F.is_one(F.one()) && F.is_zero(F.zero()) && F.to_index(F.one()) == 1);
    bool lanza = false;
    try {
        (void)F.inv(F.zero());
    } catch (const division_by_zero&) {
        lanza = true;
    }
    CHECK_MSG(lanza, ("inv(0) lanza division_by_zero" + tag).c_str());

    // 3. Polinomios.
    auto par = [&](std::size_t na, std::size_t nb) {
        const auto ai = rand_ints(R, q, na), bi = rand_ints(R, q, nb);
        return std::tuple<PG, PG, PF, PF>(PG(G, conv(G, ai)), PG(G, conv(G, bi)), PF(F, conv(F, ai)), PF(F, conv(F, bi)));
    };
    {
        auto [a, b, fa, fb] = par(40, 23);
        for (MulAlgo al : {MulAlgo::Auto, MulAlgo::Schoolbook, MulAlgo::Karatsuba, MulAlgo::FFT, MulAlgo::Kronecker})
            CHECK_MSG(big(fa.mul(fb, al)) == big(a.mul(b, al)), ("mul 40 x 23" + tag).c_str());
        CHECK_MSG(big(fa * fa) == big(a * a) && big(fa + fb) == big(a + b) && big(fa - fb) == big(a - b) && big(-fa) == big(-a),
                  ("cuadrado, suma, resta y opuesto" + tag).c_str());
        auto [q1, r1] = a.divmod(b);
        auto [q2, r2] = fa.divmod(fb);
        CHECK_MSG(big(q2) == big(q1) && big(r2) == big(r1), ("divmod" + tag).c_str());
        CHECK_MSG(big(PF::gcd(fa, fb)) == big(PG::gcd(a, b)), ("gcd" + tag).c_str());
        const auto e = PG::gcd_ext(a, b);
        const auto fe = PF::gcd_ext(fa, fb);
        CHECK_MSG(big(fe.g) == big(e.g) && big(fe.x) == big(e.x) && big(fe.y) == big(e.y), ("gcd_ext" + tag).c_str());
        CHECK_MSG(big(fa.derivative()) == big(a.derivative()) && big(fa.monic()) == big(a.monic()), ("derivative/monic" + tag).c_str());
        const BigInt x0 = R.below(q);
        CHECK_MSG(F.to_index(fa.evaluate(F.from_index(x0))) == G.to_index(a.evaluate(G.from_index(x0))), ("evaluate" + tag).c_str());
        CHECK_MSG(fa.to_string() == a.to_string(), ("to_string" + tag).c_str());
        auto [c, d, fc, fd] = par(9, 8);
        const BigInt k = p + 12345;
        CHECK_MSG(big(PF::pow_mod(fc, k, fd)) == big(PG::pow_mod(c, k, d)), ("pow_mod" + tag).c_str());
        CHECK_MSG(big(PF::pow_mod(PF::variable(F), k, fd)) == big(PG::pow_mod(PG::variable(G), k, d)), ("pow_mod con base x" + tag).c_str());
        // Factor común y mcd no trivial.
        CHECK_MSG(big(PF::gcd(fa * fc, fb * fc)) == big(PG::gcd(a * c, b * c)), ("gcd con factor común" + tag).c_str());
    }
    if (grande) {
        // Tamaños por encima del umbral de Kronecker (32 coeficientes): el
        // hueco se reduce con el acumulador del cuerpo base.
        auto [a, b, fa, fb] = par(150, 90);
        CHECK_MSG(big(fa * fb) == big(a * b) && big(fa.mul(fb, MulAlgo::Kronecker)) == big(a.mul(b, MulAlgo::Kronecker)),
                  ("producto 150 x 90 (Kronecker)" + tag).c_str());
        CHECK_MSG(big(fa * fa) == big(a * a), ("cuadrado de 150 (Kronecker)" + tag).c_str());
        auto [q1, r1] = (a * b).divmod(b);
        auto [q2, r2] = (fa * fb).divmod(fb);
        CHECK_MSG(big(q2) == big(q1) && big(r2) == big(r1), ("divmod 239 / 89" + tag).c_str());
        CHECK_MSG(big(PF::gcd(fa, fb)) == big(PG::gcd(a, b)), ("gcd 150, 90" + tag).c_str());
    }
    // Factorización e irreducibilidad con la misma semilla.
    for (int ronda = 0; ronda < (grande ? 3 : 2); ++ronda) {
        PG f = PG(G, conv(G, rand_ints(R, q, 4))) * PG(G, conv(G, rand_ints(R, q, 3))) * PG(G, conv(G, rand_ints(R, q, 2)));
        if (ronda == 1) f = f * f;
        if (ronda == 2) {  // raíces en el cuerpo: varios factores lineales, ordenados por el orden canónico
            f = PG::one(G);
            for (int i = 0; i < 5; ++i) f = f * (PG::variable(G) - PG(G, conv(G, rand_ints(R, q, 1))));
        }
        if (f.is_zero() || f.degree() < 1) f = PG::variable(G);
        const PF ff(F, conv(F, big(f)));
        set_seed(semilla + 31 + static_cast<unsigned long>(ronda));
        const auto fac = f.factor();
        const bool irr = f.is_irreducible();
        const BigInt s_g = rand_below(BigInt(1000000007));
        set_seed(semilla + 31 + static_cast<unsigned long>(ronda));
        const auto ffac = ff.factor();
        const bool firr = ff.is_irreducible();
        const BigInt s_f = rand_below(BigInt(1000000007));
        bool okf = fac.factors.size() == ffac.factors.size() && F.to_index(ffac.leading) == G.to_index(fac.leading) && irr == firr &&
                   s_g == s_f;
        for (std::size_t i = 0; okf && i < fac.factors.size(); ++i)
            okf = big(ffac.factors[i].first) == big(fac.factors[i].first) && ffac.factors[i].second == fac.factors[i].second;
        CHECK_MSG(okf, ("factor e is_irreducible (mismo orden y mismo generador)" + tag).c_str());
    }
    // P::random y K.random con la misma semilla.
    set_seed(semilla + 3);
    const PG rg = PG::random(G, 12);
    const BigInt rgx = G.to_index(G.random());
    set_seed(semilla + 3);
    const PF rf = PF::random(F, 12);
    CHECK_MSG(big(rf) == big(rg) && F.to_index(F.random()) == rgx, ("P::random y K.random" + tag).c_str());

    // 4. Generador en frío: cuerpos nuevos con el mismo módulo y la misma semilla.
    for (auto [na, nb] : std::vector<std::pair<std::size_t, std::size_t>>{{20, 20}, {40, 40}, {5, 70}, {33, 33}}) {
        const auto ai = rand_ints(R, q, na), bi = rand_ints(R, q, nb);
        set_seed(semilla + 50);
        Fq G2(Fp(p), G.modulus());
        const PG c = PG(G2, conv(G2, ai)) * PG(G2, conv(G2, bi));
        const bool v_g = G2.fft_cache_.empty();
        const BigInt s_g = rand_below(BigInt(1000000007));
        set_seed(semilla + 50);
        FN F2(BaseN(p), G.modulus());
        const PF fc = PF(F2, conv(F2, ai)) * PF(F2, conv(F2, bi));
        CHECK_MSG(big(fc) == big(c) && v_g == F2.fft_cache_.empty() && rand_below(BigInt(1000000007)) == s_g,
                  ("producto en frío (valor, caché y generador)" + tag).c_str());
    }
    // Raíz base de la FFT del cuerpo extensión.
    {
        set_seed(semilla + 60);
        Fq G2(Fp(p), G.modulus());
        const BigInt r = G2.to_index(G2.fft_base_root());
        const BigInt s_g = rand_below(BigInt(1000000007));
        set_seed(semilla + 60);
        FN F2(BaseN(p), G.modulus());
        CHECK_MSG(F2.to_index(F2.fft_base_root()) == r && rand_below(BigInt(1000000007)) == s_g, ("fft_base_root" + tag).c_str());
    }
}

// FqT<FpN>(q) descompone q = p^n igual que Fq(q).
template <class BaseN>
void test_desde_q(const BigInt& p, unsigned long n, const char* nombre) {
    const BigInt q = ipow(p, n);
    set_seed(99);
    Fq G(q);
    set_seed(99);
    FqT<BaseN> F(q);
    CHECK_MSG(F.modulus() == G.modulus() && F.characteristic() == p && F.extension_degree() == n, nombre);
}

}  // namespace

int main() {
    // (Tipo de retorno explícito: sin él la lambda devolvería la expresión perezosa de GMP,
    // que apunta al temporal BigInt(1) ya destruido.)
    const auto pot2 = [](unsigned k) -> BigInt { return BigInt(1) << k; };
    const BigInt m127 = pot2(127) - 1, gold = pot2(64) - pot2(32) + 1, p63 = pot2(62) + 135;
    const BigInt p129 = pot2(128) + 51, p192 = pot2(192) - pot2(64) - 1;
    const BigInt p25519 = pot2(255) - 19, secp = pot2(256) - pot2(32) - 977;
    const BigInt bls("52435875175126190479447740508185965837690552500527637822603658699938581184513");
    unsigned long s = 1000;

    // FqT<FpN<2>>: p de 63 a 128 bits.
    test_extension<FpN2>(m127, 2, s++, true, "F_(2^127-1), FpN2");
    test_extension<FpN2>(m127, 3, s++, false, "F_(2^127-1), FpN2");
    test_extension<FpN2>(gold, 2, s++, true, "F_(2^64-2^32+1), FpN2");
    test_extension<FpN2>(gold, 5, s++, false, "F_(2^64-2^32+1), FpN2");
    test_extension<FpN2>(p63, 4, s++, false, "primo de 63 bits, FpN2");
    // FqT<FpN<3>>: p de 129 a 192 bits.
    test_extension<FpN3>(p192, 2, s++, true, "P-192, FpN<3>");
    test_extension<FpN3>(p129, 3, s++, false, "2^128+51, FpN<3>");
    // FqT<FpN<4>>: p de 193 a 256 bits.
    test_extension<FpN4>(p25519, 2, s++, true, "2^255-19, FpN<4>");
    test_extension<FpN4>(bls, 2, s++, false, "r de BLS12-381, FpN<4>");
    test_extension<FpN4>(secp, 3, s++, false, "secp256k1, FpN<4>");
    test_extension<FpN4>(p25519, 6, s++, false, "2^255-19, FpN<4>");

    test_desde_q<FpN2>(m127, 2, "FqT<FpN2>(q) = Fq(q)");
    test_desde_q<FpN3>(p192, 2, "FqT<FpN<3>>(q) = Fq(q)");
    test_desde_q<FpN4>(p25519, 3, "FqT<FpN<4>>(q) = Fq(q)");
    return check::summary("test_fase14_fq_fpn");
}
