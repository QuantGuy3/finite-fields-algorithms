// Ayudantes comunes de los tests: generador pseudoaleatorio propio, conversiones
// de polinomios a BigInt, comprobación de excepciones y copias de referencia.
// Van aparte de check.hpp (que solo cuenta aciertos y fallos).
#pragma once
#include "alcp/alcp.hpp"

#include <cstddef>
#include <cstdint>
#include <exception>
#include <string>
#include <typeinfo>
#include <utility>
#include <vector>

namespace apoyo {

using alcp::BigInt;

// Generador splitmix64 propio, independiente del de la librería.  Su secuencia
// fija los casos que prueba cada test: no cambiar las constantes.
// RecortaBits distingue las dos formas históricas de below():
//   false: n_palabras = ceil((bits(n) + 64) / 64) palabras, sin recorte.
//   true:  bits(bits(n) + 64) recorta los bits sobrantes de la palabra alta
//          (así lo hacían test_fase7_fpn y test_fase11_fpn).
// Dan valores distintos con la misma semilla, por eso no se unifican.
template <bool RecortaBits = false>
struct RngT {
    std::uint64_t s;

    std::uint64_t next() {
        std::uint64_t z = (s += 0x9E3779B97F4A7C15ULL);
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
        return z ^ (z >> 31);
    }
    std::size_t hasta(std::size_t n) { return static_cast<std::size_t>(next() % n); }

    // Entero aleatorio de n bits como mucho.
    BigInt bits(unsigned n) {
        BigInt r = 0;
        for (unsigned i = 0; i < n; i += 64) r = (r << 64) + palabra();
        return r >> ((n + 63) / 64 * 64 - n);
    }

    // Entero aleatorio en [0, n) con 64 bits de margen para que el sesgo sea despreciable.
    BigInt below(const BigInt& n) {
        if constexpr (RecortaBits) {
            return bits(static_cast<unsigned>(alcp::bit_length(n)) + 64) % n;
        } else {
            BigInt r = 0;
            for (std::size_t i = 0; i < alcp::bit_length(n) + 64; i += 64) r = (r << 64) + palabra();
            return r % n;
        }
    }

private:
    BigInt palabra() {
        const std::uint64_t x = next();
        BigInt w;
        mpz_import(w.get_mpz_t(), 1, -1, 8, 0, 0, &x);
        return w;
    }
};
using Rng = RngT<false>;
using RngRecortado = RngT<true>;

// Enteros aleatorios en [0, n).
template <class G>
std::vector<BigInt> rand_ints(G& R, const BigInt& n, std::size_t len) {
    std::vector<BigInt> v;
    for (std::size_t i = 0; i < len; ++i) v.push_back(R.below(n));
    return v;
}

// Coeficientes como BigInt (índice en F_q, o valor en F_p), para comparar backends.
template <class K>
std::vector<BigInt> big(const alcp::Poly<K>& p) {
    std::vector<BigInt> r;
    for (const auto& c : p.coeffs()) {
        if constexpr (requires { p.field().to_index(c); }) r.push_back(p.field().to_index(c));
        else r.push_back(p.field().to_bigint(c));
    }
    return r;
}

inline std::vector<BigInt> big(const std::vector<long>& v) {
    std::vector<BigInt> r;
    for (long x : v) r.emplace_back(x);
    return r;
}

// De BigInt a elementos del cuerpo K, vía from_index.
template <class K>
std::vector<typename K::Elem> conv(const K& F, const std::vector<BigInt>& v) {
    std::vector<typename K::Elem> e;
    for (const auto& x : v) e.push_back(F.from_index(x));
    return e;
}

// ¿f lanza exactamente Ex (no una derivada)?  Si se pasa msg, recibe what().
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

// Cómo se llenan los vectores de prueba: elementos al azar del cuerpo, o todos
// p - 1 (el peor caso de los acarreos).  kRellenos recorre los dos.
enum class Relleno { aleatorio, maximo };
inline constexpr Relleno kRellenos[] = {Relleno::aleatorio, Relleno::maximo};

// Vector de n elementos de Fp64 llenado según r (aleatorio consume K.random()).
inline std::vector<std::uint64_t> vector_fp64(const alcp::Fp64& K, std::size_t n, Relleno r) {
    std::vector<std::uint64_t> v(n);
    for (auto& x : v) x = r == Relleno::maximo ? K.modulus64() - 1 : K.random();
    return v;
}

// g(h) mod m por Horner, solo con mul_school y divmod_school (referencia lenta).
inline alcp::Poly<alcp::Fp64> compone_ref(const alcp::Poly<alcp::Fp64>& g, const alcp::Poly<alcp::Fp64>& h,
                                          const alcp::Poly<alcp::Fp64>& m) {
    using P = alcp::Poly<alcp::Fp64>;
    const alcp::Fp64& K = m.field();
    P acc = P::zero(K);
    const auto c = g.coeffs();
    for (std::size_t i = c.size(); i-- > 0;) acc = acc.mul_school(h).divmod_school(m).second + P::constant(K, c[i]);
    return acc.divmod_school(m).second;
}

// Euclides de referencia con el resto que se le pase: resto(a, b) = a mod b.
template <class F, class Resto>
alcp::Poly<F> mcd_con(alcp::Poly<F> a, alcp::Poly<F> b, Resto resto) {
    while (!b.is_zero()) {
        alcp::Poly<F> r = resto(a, b);
        a = std::move(b);
        b = std::move(r);
    }
    return a.is_zero() ? a : a.monic();
}

// Euclides clásico con el % de Poly: copia del bucle original de gcd_classic.
template <class F>
alcp::Poly<F> mcd_clasico(alcp::Poly<F> a, alcp::Poly<F> b) {
    return mcd_con(std::move(a), std::move(b), [](const alcp::Poly<F>& x, const alcp::Poly<F>& y) { return x % y; });
}

// Euclides con divmod_school (genérico, no pasa por euclides::): referencia lenta.
template <class F>
alcp::Poly<F> mcd_escolar(alcp::Poly<F> a, alcp::Poly<F> b) {
    return mcd_con(std::move(a), std::move(b),
                   [](const alcp::Poly<F>& x, const alcp::Poly<F>& y) { return x.divmod_school(y).second; });
}

// ¿Es a menor que b en el orden canónico del cuerpo? (menor() si existe; si no, operator<).
template <class K>
bool menor_elem(const K& F, const typename K::Elem& a, const typename K::Elem& b) {
    if constexpr (requires { F.menor(a, b); }) return F.menor(a, b);
    else return a < b;
}

// a^k mod m: cadena de cuadrados con los productos de la regla Auto y un Reducer
// (el pow_mod de las fases 4-8).
template <class F>
alcp::Poly<F> pow_mod_anterior(alcp::Poly<F> a, BigInt k, const alcp::Poly<F>& m) {
    const F& K = a.field();
    const typename alcp::Poly<F>::Reducer red(m);
    alcp::Poly<F> result = red.reduce(alcp::Poly<F>::one(K));
    a = a % m;
    while (k > 0) {
        if (mpz_odd_p(k.get_mpz_t())) result = red.reduce(result * a);
        k >>= 1;
        if (k > 0) a = red.reduce(a * a);
    }
    return result;
}

// ¿Dan fa (cuerpo de referencia) y fb (cuerpo F) la misma factorización?
template <class A, class B, class K>
bool mismos_factores(const A& fa, const B& fb, const K& F) {
    bool ok = fa.factors.size() == fb.factors.size() && F.to_bigint(fb.leading) == fa.leading;
    for (std::size_t i = 0; ok && i < fa.factors.size(); ++i)
        ok = big(fb.factors[i].first) == big(fa.factors[i].first) && fb.factors[i].second == fa.factors[i].second;
    return ok;
}

}  // namespace apoyo

#define CHECK_THROWS(Ex, expr) CHECK_MSG(::apoyo::throws_exactly<Ex>([&] { (void)(expr); }), "lanza " #Ex ": " #expr)
