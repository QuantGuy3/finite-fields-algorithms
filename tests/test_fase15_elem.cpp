// test_fase15_elem.cpp — Fase 15: elementos de FqT en línea (VecCorto).
//
// Con un cuerpo base de palabras fijas (Fp64, FpN<N>) el elemento de FqT deja
// de ser un std::vector y pasa a ser un VecCorto, que guarda los coeficientes
// dentro del objeto mientras quepan y, si no, en el montón.  Es solo dónde
// viven los coeficientes: los valores y el consumo del generador no cambian.
//
// El contenedor se prueba en test_fase15_vec_corto.cpp.
//
//   2. Representación: qué cuerpos van en línea, con qué capacidad, y que cada
//      operación de FqT devuelve un elemento de n coeficientes, en línea
//      exactamente cuando n cabe.
//   3. Paridad con Fq (GMP, que sigue con std::vector) en grados de extensión a
//      los dos lados de la capacidad: elementos, inverso (también frente a
//      inv_fermat), polinomios, factorización con la misma semilla y generador.
//   4. FqSwar y FqTab, que usan los elementos de Fq64.
#include "alcp/alcp.hpp"
#include "check.hpp"

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <string>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

using namespace alcp;

namespace {

// Generador propio (independiente del de la librería).
struct Rng {
    std::uint64_t s;
    std::uint64_t next() {
        std::uint64_t z = (s += 0x9E3779B97F4A7C15ULL);
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
        return z ^ (z >> 31);
    }
    std::size_t hasta(std::size_t n) { return static_cast<std::size_t>(next() % n); }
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

// ---------------------------------------------------------------- 2. representación
static_assert(Fq64::kElemEnLinea && FqN2::kElemEnLinea && FqN3::kElemEnLinea && FqN4::kElemEnLinea && FqSwar::kElemEnLinea);
static_assert(!Fq::kElemEnLinea && std::is_same_v<Fq::Elem, std::vector<BigInt>>);
static_assert(std::is_same_v<FqSwar::Elem, Fq64::Elem>);
#if !defined(ALCP_FQ_ELEM_VECTOR) && ALCP_FQ_ELEM_BYTES == 64
static_assert(Fq64::Elem::kEnLinea == 8 && FqN2::Elem::kEnLinea == 4 && FqN3::Elem::kEnLinea == 2 && FqN4::Elem::kEnLinea == 2);
#endif
static_assert(fft::elem_medio<Fq64::Elem> && !fft::elem_medio<FqN2::Elem> && !fft::elem_medio<std::uint64_t>);

template <class K>
std::vector<BigInt> big(const Poly<K>& p) {
    std::vector<BigInt> r;
    for (const auto& c : p.coeffs()) r.push_back(p.field().to_index(c));
    return r;
}
template <class K>
std::vector<typename K::Elem> conv(const K& F, const std::vector<BigInt>& v) {
    std::vector<typename K::Elem> e;
    for (const auto& x : v) e.push_back(F.from_index(x));
    return e;
}
std::vector<BigInt> rand_ints(Rng& R, const BigInt& n, std::size_t len) {
    std::vector<BigInt> v;
    for (std::size_t i = 0; i < len; ++i) v.push_back(R.below(n));
    return v;
}
template <class K>
bool menor_elem(const K& F, const typename K::Elem& a, const typename K::Elem& b) {
    if constexpr (requires { F.menor(a, b); }) return F.menor(a, b);
    else return a < b;
}

// ¿Tiene e la forma que debe: n coeficientes, en línea si y solo si caben?
template <class K>
bool forma(const K& F, const typename K::Elem& e) {
    const std::size_t n = F.extension_degree();
    return e.size() == n && e.en_linea() == (n <= K::Elem::kEnLinea);
}

// ---------------------------------------------------------------- 3. paridad con Fq
// FN es un FqT sobre palabras (o FqSwar); se construye con (base, módulo).
template <class FN, class Base>
void test_paridad(const BigInt& p, unsigned long n, unsigned long semilla, const char* nombre) {
    using PG = Poly<Fq>;
    using PF = Poly<FN>;
    const std::string tag = std::string(" (") + nombre + ", grado " + std::to_string(n) + ")";
    set_seed(semilla);
    const Fq G(p, n);
    const FN F(Base(p), G.modulus());
    const BigInt q = G.cardinality();
    Rng R{semilla * 7919 + n};

    // Elementos: valor y forma del resultado de cada operación.
    bool ok = true, formas = true;
    for (int it = 0; it < 80 && ok; ++it) {
        // También elementos de grado bajo (coeficientes altos nulos) y constantes.
        BigInt x = R.below(q), y = R.below(q);
        if (it == 0) x = 0;
        if (it == 1) x = 1;
        if (it == 2) x = q - 1;
        if (it % 5 == 3) y = R.below(p);          // constante
        if (it % 5 == 4) y = R.below(p * p) + 1;  // grado <= 1
        if (it % 7 == 6) y = ipow(p, n - 1) * (R.below(p - 1) + 1);  // solo el coeficiente más alto
        const auto a = F.from_index(x), b = F.from_index(y);
        const auto ga = G.from_index(x), gb = G.from_index(y);
        formas = formas && forma(F, a) && forma(F, F.add(a, b)) && forma(F, F.sub(a, b)) && forma(F, F.neg(a)) && forma(F, F.mul(a, b)) &&
                 forma(F, F.zero()) && forma(F, F.one()) && forma(F, F.from_int(x)) && forma(F, F.pow(a, BigInt(3)));
        ok = ok && F.to_index(a) == x && F.to_index(F.add(a, b)) == G.to_index(G.add(ga, gb));
        ok = ok && F.to_index(F.sub(a, b)) == G.to_index(G.sub(ga, gb)) && F.to_index(F.neg(a)) == G.to_index(G.neg(ga));
        ok = ok && F.to_index(F.mul(a, b)) == G.to_index(G.mul(ga, gb)) && F.to_index(F.mul(a, a)) == G.to_index(G.mul(ga, ga));
        ok = ok && F.eq(a, b) == G.eq(ga, gb) && F.is_zero(a) == G.is_zero(ga) && F.is_one(a) == G.is_one(ga);
        ok = ok && menor_elem(F, a, b) == (ga < gb) && menor_elem(F, b, a) == (gb < ga) && F.to_string(a) == G.to_string(ga);
        if (y != 0) {
            const auto ib = F.inv(b);
            formas = formas && forma(F, ib) && forma(F, F.div(a, b));
            ok = ok && F.to_index(ib) == G.to_index(G.inv(gb)) && F.is_one(F.mul(ib, b));
            if (it < 12) ok = ok && F.eq(ib, F.inv_fermat(b));
            ok = ok && F.to_index(F.div(a, b)) == G.to_index(G.div(ga, gb));
            ok = ok && F.to_index(F.pow(b, BigInt(-3))) == G.to_index(G.pow(gb, BigInt(-3)));
        }
        if (it < 5) ok = ok && F.to_index(F.pth_root(a)) == G.to_index(G.pth_root(ga));
        std::vector<BigInt> v = rand_ints(R, p * 5, n + 3);
        v[0] -= p * 2;
        const auto fv = F.from_vector(v);
        formas = formas && forma(F, fv);
        ok = ok && F.to_index(fv) == G.to_index(G.from_vector(v));
        // Acumulador perezoso: a + a·b + b·b.
        typename FN::Acc s;
        F.acc_set(s, a);
        F.acc_fma(s, a, b);
        F.acc_fma(s, b, b);
        const auto r = F.acc_reduce(s);
        formas = formas && forma(F, r);
        ok = ok && F.to_index(r) == G.to_index(G.add(ga, G.add(G.mul(ga, gb), G.mul(gb, gb))));
    }
    CHECK_MSG(ok, ("elementos = Fq" + tag).c_str());
    CHECK_MSG(formas, ("cada resultado tiene n coeficientes, en línea si caben" + tag).c_str());
    bool lanza = false;
    try {
        (void)F.inv(F.zero());
    } catch (const division_by_zero&) {
        lanza = true;
    }
    CHECK_MSG(lanza, ("inv(0) lanza division_by_zero" + tag).c_str());
    set_seed(semilla + 3);
    const BigInt rg = G.to_index(G.random());
    set_seed(semilla + 3);
    const auto rf = F.random();
    CHECK_MSG(F.to_index(rf) == rg && forma(F, rf), ("random" + tag).c_str());

    // Polinomios.
    auto par = [&](std::size_t na, std::size_t nb) {
        const auto ai = rand_ints(R, q, na), bi = rand_ints(R, q, nb);
        return std::tuple<PG, PG, PF, PF>(PG(G, conv(G, ai)), PG(G, conv(G, bi)), PF(F, conv(F, ai)), PF(F, conv(F, bi)));
    };
    {
        auto [a, b, fa, fb] = par(34, 21);
        for (MulAlgo al : {MulAlgo::Auto, MulAlgo::Schoolbook, MulAlgo::Karatsuba, MulAlgo::Kronecker})
            CHECK_MSG(big(fa.mul(fb, al)) == big(a.mul(b, al)), ("mul 34 x 21" + tag).c_str());
        // La FFT del cuerpo extensión (mariposas con sumas, restas y productos
        // de elementos), donde el cuerpo tiene raíces de orden 64.
        if (G.fft_capacity() >= 6)
            CHECK_MSG(big(fa.mul(fb, MulAlgo::FFT)) == big(a.mul(b, MulAlgo::FFT)), ("mul 34 x 21 con FFT" + tag).c_str());
        CHECK_MSG(big(fa * fa) == big(a * a) && big(fa + fb) == big(a + b) && big(fa - fb) == big(a - b) && big(-fa) == big(-a),
                  ("cuadrado, suma, resta y opuesto" + tag).c_str());
        auto [q1, r1] = a.divmod(b);
        auto [q2, r2] = fa.divmod(fb);
        CHECK_MSG(big(q2) == big(q1) && big(r2) == big(r1), ("divmod" + tag).c_str());
        CHECK_MSG(big(PF::gcd(fa, fb)) == big(PG::gcd(a, b)), ("gcd" + tag).c_str());
        const auto e = PG::gcd_ext(a, b);
        const auto fe = PF::gcd_ext(fa, fb);
        CHECK_MSG(big(fe.g) == big(e.g) && big(fe.x) == big(e.x) && big(fe.y) == big(e.y), ("gcd_ext" + tag).c_str());
        auto [c, d, fc, fd] = par(7, 6);
        CHECK_MSG(big(PF::gcd(fa * fc, fb * fc)) == big(PG::gcd(a * c, b * c)), ("gcd con factor común" + tag).c_str());
        const BigInt k = p + 321;
        CHECK_MSG(big(PF::pow_mod(fc, k, fd)) == big(PG::pow_mod(c, k, d)), ("pow_mod" + tag).c_str());
        CHECK_MSG(big(fa.derivative()) == big(a.derivative()) && big(fa.monic()) == big(a.monic()) && fa.to_string() == a.to_string(),
                  ("derivative, monic y to_string" + tag).c_str());
        bool formas_pol = true;
        for (const auto& coef : (fa * fb).coeffs()) formas_pol = formas_pol && forma(F, coef);
        for (const auto& coef : q2.coeffs()) formas_pol = formas_pol && forma(F, coef);
        for (const auto& coef : fe.x.coeffs()) formas_pol = formas_pol && forma(F, coef);
        CHECK_MSG(formas_pol, ("los coeficientes de los resultados tienen su forma" + tag).c_str());
    }
    // Factorización con la misma semilla: factores en el mismo orden y mismo generador.
    for (int ronda = 0; ronda < 2; ++ronda) {
        PG f = PG(G, conv(G, rand_ints(R, q, 3))) * PG(G, conv(G, rand_ints(R, q, 3)));
        if (ronda == 1) {  // raíces en el cuerpo: factores lineales, por el orden canónico
            f = PG::one(G);
            for (int i = 0; i < 4; ++i) f = f * (PG::variable(G) - PG(G, conv(G, rand_ints(R, q, 1))));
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
    // Generador en frío: cuerpos nuevos, misma semilla, producto de la regla Auto.
    for (auto [na, nb] : std::vector<std::pair<std::size_t, std::size_t>>{{20, 20}, {40, 40}, {5, 70}}) {
        const auto ai = rand_ints(R, q, na), bi = rand_ints(R, q, nb);
        set_seed(semilla + 50);
        Fq G2(Fp(p), G.modulus());
        const PG c = PG(G2, conv(G2, ai)) * PG(G2, conv(G2, bi));
        const bool v_g = G2.fft_cache_.empty();
        const BigInt s_g = rand_below(BigInt(1000000007));
        set_seed(semilla + 50);
        FN F2(Base(p), G.modulus());
        const PF fc = PF(F2, conv(F2, ai)) * PF(F2, conv(F2, bi));
        CHECK_MSG(big(fc) == big(c) && v_g == F2.fft_cache_.empty() && rand_below(BigInt(1000000007)) == s_g,
                  ("producto en frío (valor, caché y generador)" + tag).c_str());
    }
}

// ---------------------------------------------------------------- 4. FqTab
void test_fqtab() {
    set_seed(8);
    const FqTab T(BigInt(3), 5);
    const Fq64& ref = T.reference();
    bool ok = true;
    for (std::uint32_t i = 0; i < 243; ++i) {
        const auto e = T.from_index(BigInt(static_cast<unsigned long>(i)));
        const Fq64::Elem v = T.decode(e);
        const std::vector<std::uint64_t> c = T.to_coeffs(e);
        ok = ok && v.size() == 5 && v.en_linea() && c == v.vector() && T.encode(v) == e && ref.to_index(v) == BigInt(static_cast<unsigned long>(i));
        ok = ok && T.encode(c) == e;  // un std::vector se sigue aceptando como elemento
    }
    CHECK_MSG(ok, "FqTab: decode, to_coeffs y encode con los elementos de Fq64");
}

}  // namespace

int main() {

    const auto pot2 = [](unsigned k) -> BigInt { return BigInt(1) << k; };
    const BigInt m61 = pot2(61) - 1, m127 = pot2(127) - 1, p192 = pot2(192) - pot2(64) - 1, p25519 = pot2(255) - 19;
    unsigned long s = 2000;
    // Fq64: capacidad 8.  Grados 1 a 8 en línea; 9, 12 y 17, en el montón.
    for (unsigned long n : {1UL, 2UL, 3UL, 7UL, 8UL, 9UL, 12UL}) test_paridad<Fq64, Fp64>(m61, n, s++, "Fq64, F_(2^61-1)");
    for (unsigned long n : {2UL, 4UL, 8UL, 9UL, 17UL}) test_paridad<Fq64, Fp64>(BigInt(65537), n, s++, "Fq64, F_65537");
    for (unsigned long n : {3UL, 6UL, 9UL}) test_paridad<Fq64, Fp64>(BigInt(2), n, s++, "Fq64, F_2");
    // FqSwar (elementos de Fq64 con otra aritmética): en línea y en el montón.
    for (unsigned long n : {4UL, 8UL, 9UL}) test_paridad<FqSwar, Fp64>(BigInt(7), n, s++, "FqSwar, F_7");
    test_paridad<FqSwar, Fp64>(BigInt(3), 30, s++, "FqSwar, F_3");
    test_paridad<FqSwar, Fp64>(BigInt(2), 17, s++, "FqSwar, F_2");
    // FqN2: capacidad 4.  FqN3 y FqN4: capacidad 2.
    for (unsigned long n : {1UL, 2UL, 4UL, 5UL}) test_paridad<FqN2, FpN2>(m127, n, s++, "FqN2, F_(2^127-1)");
    for (unsigned long n : {1UL, 2UL, 3UL}) test_paridad<FqN3, FpN3>(p192, n, s++, "FqN3, P-192");
    for (unsigned long n : {1UL, 2UL, 3UL}) test_paridad<FqN4, FpN4>(p25519, n, s++, "FqN4, 2^255-19");
    test_fqtab();
    return check::summary("test_fase15_elem");
}
