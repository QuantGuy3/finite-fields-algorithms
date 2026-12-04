// test_fase16_ntt32.cpp — Fase 16: transformadas fijas por el camino AVX2 de 32
// bits y umbrales de hilos de la NTT en palabras.
//
//   1. Las primitivas de `medio` (directa, producto, aplica, inversa, ceros) y
//      hgcdw::fma2/final_ dan el producto escolar en los dos caminos: 32 bits
//      (p < 2^30 con AVX2) y 64 bits (p >= 2^30), también con todos los
//      coeficientes a p - 1 y con el mayor primo NTT por debajo de 2^30.
//   2. Reducer, divmod e inverse_series coinciden con la división escolar a
//      ambos lados de los umbrales nuevos de prefer_newton (20, 40, 72, 124 y
//      200), con dividendos equilibrados y desequilibrados.
//   3. pow_mod y Composer coinciden con sus versiones escolares.
//   4. gcd y gcd_ext por half-GCD (productos de matrices con fma2) coinciden
//      con el Euclides clásico.
//   5. El producto NTT da lo mismo que Kronecker justo por debajo y justo en
//      los umbrales de hilos nuevos (kParWordMin, kParWord32Min), que es donde
//      las dos transformadas directas van en hilos distintos.
//   6. En frío, nada de lo anterior consume el generador ni llena fft_cache_.
#include "alcp/alcp.hpp"
#include "check.hpp"

#include <string>
#include <utility>
#include <vector>

using namespace alcp;
using P = Poly<Fp64>;
using V = std::vector<std::uint64_t>;

namespace {

// Primos NTT: los cinco primeros van por el camino de 32 bits si hay AVX2
// (1004535809 = 479·2^21 + 1 es el mayor primo NTT habitual bajo 2^30); los
// dos últimos, siempre por el de 64 bits.
const char* const kPrimos[] = {"998244353",  "469762049",  "1004535809",         "65537",
                               "12289",      "2013265921", "4179340454199820289"};

V vec(const Fp64& K, std::size_t n, bool maximo) {
    V v(n);
    for (auto& x : v) x = maximo ? K.modulus64() - 1 : K.random();
    return v;
}

P pol(const Fp64& K, std::size_t n, bool maximo) {
    V v = vec(K, n, maximo);
    if (v.back() == 0) v.back() = 1;
    return P(K, std::move(v));
}

V relleno(const V& v, std::size_t N) {
    V r(N, 0);
    std::copy(v.begin(), v.end(), r.begin());
    return r;
}

// ------------------------------------------------------------ 1. primitivas
void test_primitivas() {
    for (const char* ps : kPrimos) {
        const Fp64 K{BigInt(ps)};
        const std::uint64_t p = K.modulus64();
        bool ok = true, camino = true;
        for (unsigned long l = 3; l <= 11 && l <= K.fft_capacity(); ++l) {
            const std::size_t N = std::size_t(1) << l;
            const auto tp = fft::tablas_sin_rng(K, l);
            const auto& t = *tp;
            // 32 bits exactamente cuando lo dice el predicado por primo y N >= 16.
            camino = camino && medio::carriles32(t) == (medio::carriles32(p) && N >= 16);
            for (int maximo = 0; maximo < 2; ++maximo) {
                const std::size_t la = N / 2, lb = N - la + 1;  // la + lb - 1 = N: sin envoltura
                const V a = vec(K, la, maximo), b = vec(K, lb, maximo), c = vec(K, la, maximo), d = vec(K, lb, maximo);
                const P ab = P(K, a).mul_school(P(K, b));
                // directa · directa -> inversa
                medio::Esp A = medio::directa(t, relleno(a, N));
                const medio::Esp B = medio::directa(t, relleno(b, N));
                ok = ok && A.size() == N && B.size() == N;
                medio::producto(t, A, B, p);
                ok = ok && P(K, medio::inversa(t, std::move(A), p)) == ab;
                // operando fijo (Fija) y aplica
                const medio::Fija F = medio::fija(tp, relleno(b, N), lb, p);
                medio::Esp A2 = medio::directa(*F.tab, relleno(a, N));
                medio::aplica(F, A2, p);
                ok = ok && F.size() == N && !F.vacia() && P(K, medio::inversa(*F.tab, std::move(A2), p)) == ab;
                // fma2: a·b + c·d, y con un sumando nulo (ceros)
                medio::Esp S;
                hgcdw::fma2(t, S, hgcdw::directa(t, a, N, p), hgcdw::directa(t, b, N, p), hgcdw::directa(t, c, N, p),
                            hgcdw::directa(t, d, N, p), p);
                ok = ok && P(K, hgcdw::final_(t, S, a, b, c, d, p)) == ab + P(K, c).mul_school(P(K, d));
                const V nulo;
                medio::Esp S0;
                hgcdw::fma2(t, S0, hgcdw::directa(t, a, N, p), hgcdw::directa(t, b, N, p),
                            hgcdw::directa(t, nulo, N, p), hgcdw::directa(t, d, N, p), p);
                ok = ok && P(K, hgcdw::final_(t, S0, a, b, nulo, d, p)) == ab;
            }
        }
        CHECK_MSG(camino, (std::string("medio::carriles32 por tabla, p = ") + ps).c_str());
        CHECK_MSG(ok, (std::string("medio: directa/producto/aplica/inversa/fma2, p = ") + ps).c_str());
    }
}

// --------------------------------------------------------------- 2. división
void test_division() {
    for (const char* ps : kPrimos) {
        const Fp64 K{BigInt(ps)};
        bool ok_red = true, ok_div = true, ok_inv = true;
        for (std::size_t n : {std::size_t(8),   std::size_t(16),  std::size_t(19),  std::size_t(20),  std::size_t(21),
                              std::size_t(22),  std::size_t(40),  std::size_t(41),  std::size_t(42),  std::size_t(72),
                              std::size_t(73),  std::size_t(74),  std::size_t(124), std::size_t(125), std::size_t(126),
                              std::size_t(200), std::size_t(201), std::size_t(202), std::size_t(256), std::size_t(385)}) {
            if (fft::fft_exponent(K, 2 * n) < 0) continue;
            for (int maximo = 0; maximo < 2; ++maximo) {
                V mc = vec(K, n + 1, maximo);
                mc.back() = 1;  // mónico
                const P m(K, std::move(mc));
                const P::Reducer red(m);
                // Dividendos: el de pow_mod (grado 2n - 2), desequilibrados y uno ya reducido.
                for (std::size_t da : {2 * n - 2, 2 * n - 1, n + 5, n + 30, n, n - 1}) {
                    for (int rep = 0; rep < 3; ++rep) {  // varias veces: la tabla del Reducer se construye a la tercera
                        const P a = pol(K, da + 1, maximo && rep == 0);
                        const auto ref = a.divmod_school(m);
                        ok_red = ok_red && red.reduce(a) == ref.second;
                        const auto dm = a.divmod(m);
                        ok_div = ok_div && dm.first == ref.first && dm.second == ref.second;
                    }
                }
                // Inverso de la serie: a·x ≡ 1 (mod x^n).
                V a = vec(K, n, maximo);
                if (a[0] == 0) a[0] = 1;
                const V x = P::inverse_series(K, a, n);
                V prod = P(K, a).mul_school(P(K, x)).coeffs();
                prod.resize(n, 0);
                bool uno = x.size() == n && prod[0] == 1;
                for (std::size_t i = 1; i < n; ++i) uno = uno && prod[i] == 0;
                ok_inv = ok_inv && uno;
            }
        }
        CHECK_MSG(ok_red, (std::string("Reducer::reduce == escolar, p = ") + ps).c_str());
        CHECK_MSG(ok_div, (std::string("divmod == escolar, p = ") + ps).c_str());
        CHECK_MSG(ok_inv, (std::string("inverse_series, p = ") + ps).c_str());
    }
}

// ----------------------------------------------------- 3. pow_mod y Composer
P pow_ref(P a, unsigned long k, const P& m) {
    P r = P::one(m.field());
    a = a.divmod_school(m).second;
    for (; k > 0; k >>= 1) {
        if (k & 1) r = r.mul_school(a).divmod_school(m).second;
        a = a.mul_school(a).divmod_school(m).second;
    }
    return r;
}

P compone_ref(const P& g, const P& h, const P& m) {
    const Fp64& K = m.field();
    P acc = P::zero(K);
    const auto c = g.coeffs();
    for (std::size_t i = c.size(); i-- > 0;) acc = acc.mul_school(h).divmod_school(m).second + P::constant(K, c[i]);
    return acc.divmod_school(m).second;
}

void test_potencia_y_composicion() {
    for (const char* ps : kPrimos) {
        const Fp64 K{BigInt(ps)};
        bool ok_pow = true, ok_comp = true;
        for (std::size_t n : {std::size_t(24), std::size_t(50), std::size_t(70), std::size_t(130)}) {
            if (fft::fft_exponent(K, 2 * n) < 0) continue;
            V mc = vec(K, n + 1, false);
            mc.back() = 1;
            const P m(K, std::move(mc));
            const P a = pol(K, n, false), h = pol(K, n, true);
            ok_pow = ok_pow && P::pow_mod(a, BigInt(1000003), m) == pow_ref(a, 1000003UL, m);
            const P::Reducer red(m);
            for (std::size_t k : {std::size_t(1), std::size_t(9), n}) {
                const P::Composer comp(h, red, k);
                ok_comp = ok_comp && comp.compose(a) == compone_ref(a, h, m);
            }
        }
        CHECK_MSG(ok_pow, (std::string("pow_mod == escolar, p = ") + ps).c_str());
        CHECK_MSG(ok_comp, (std::string("Composer == Horner escolar, p = ") + ps).c_str());
    }
}

// ----------------------------------------------------------------- 4. half-GCD
void test_hgcd() {
    for (const char* ps : {"998244353", "1004535809", "4179340454199820289"}) {
        const Fp64 K{BigInt(ps)};
        bool ok = true;
        for (int grado : {700, 2100}) {
            const P c = pol(K, 41, false);  // factor común de grado 40
            const P a = pol(K, static_cast<std::size_t>(grado) + 1, false) * c;
            const P b = pol(K, static_cast<std::size_t>(grado), false) * c;
            const P g = P::gcd(a, b);
            ok = ok && g == P::gcd_classic(a, b) && g.degree() >= 40;
            const auto e = P::gcd_ext(a, b);
            ok = ok && e.g == g && e.x * a + e.y * b == g;
        }
        CHECK_MSG(ok, (std::string("gcd y gcd_ext por half-GCD == clásico, p = ") + ps).c_str());
    }
}

// ------------------------------------------------------- 5. umbrales de hilos
void test_hilos() {
    std::printf("  hilos: %u; kParWordMin = %zu, kParWord32Min = %zu\n", par::max_threads(), fft::kParWordMin,
                fft::kParWord32Min);
    CHECK_MSG(fft::kParWord32Min >= fft::kParWordMin, "el camino AVX2 necesita transformadas mayores para repartir");
    const std::pair<const char*, std::size_t> casos[] = {{"998244353", fft::kParWord32Min},
                                                         {"4179340454199820289", fft::kParWordMin}};
    for (const auto& [ps, umbral] : casos) {
        const Fp64 K{BigInt(ps)};
        bool ok = true;
        for (std::size_t n : {umbral / 2, umbral}) {  // sin hilos y con hilos
            const P a = pol(K, n / 2, false), b = pol(K, n - n / 2 + 1, true);  // L = n exacto
            ok = ok && a.coeffs().size() + b.coeffs().size() - 1 == n;
            ok = ok && a.mul(b, MulAlgo::FFT) == a.mul(b, MulAlgo::Kronecker);
            ok = ok && a.mul(a, MulAlgo::FFT) == a.mul(a, MulAlgo::Kronecker);
        }
        CHECK_MSG(ok, (std::string("producto NTT == Kronecker en el umbral de hilos, p = ") + ps).c_str());
    }
}

// --------------------------------------------------------- 6. generador en frío
void test_generador() {
    for (const char* ps : {"998244353", "12289", "4179340454199820289"}) {
        set_seed(909);
        const Fp64 R{BigInt(ps)};
        const P m0 = pol(R, 131, false), a0 = pol(R, 259, false), b0 = pol(R, 2101, false), c0 = pol(R, 2100, false);
        const BigInt sig_ref = rand_below(BigInt(1000000007));

        set_seed(909);
        const Fp64 K{BigInt(ps)};  // cuerpo nuevo: caché FFT vacía
        const P m = pol(K, 131, false), a = pol(K, 259, false), b = pol(K, 2101, false), c = pol(K, 2100, false);
        bool ok = m == P(K, m0.coeffs()) && a == P(K, a0.coeffs()) && b == P(K, b0.coeffs()) && c == P(K, c0.coeffs());
        const P::Reducer red(m);
        ok = ok && red.reduce(a) == a.divmod_school(m).second;
        ok = ok && a.divmod(m).second == a.divmod_school(m).second;
        ok = ok && P::gcd(b, c) == P::gcd_classic(b, c);
        const P::Composer comp(a, red, 12);
        ok = ok && comp.compose(m) == compone_ref(m, a, m);
        ok = ok && K.fft_cache_.empty();
        ok = ok && rand_below(BigInt(1000000007)) == sig_ref;
        CHECK_MSG(ok, (std::string("en frío: mismos resultados, generador intacto y caché vacía, p = ") + ps).c_str());
    }
}

}  // namespace

int main() {
    set_seed(20261115);
    test_primitivas();
    test_division();
    test_potencia_y_composicion();
    test_hgcd();
    test_hilos();
    test_generador();
    return check::summary("test_fase16_ntt32");
}
