// test_fase9_edf.cpp — Fase 9: factorización de igual grado con norma por
// Frobenius.
//
// equal_degree_split calcula ahora a^((q^r-1)/2) mod g como N^((q-1)/2), con
// N = a·a^q·...·a^(q^(r-1)) obtenido por composición con x^q mod g, cuando q
// es impar, r >= 2, compensa y ningún producto puede tocar el generador.  El
// polinomio b es el mismo, así que los factores, su ORDEN y el consumo del
// generador aleatorio deben ser idénticos a los de antes.
//
//   1. equal_degree frente a una copia del algoritmo anterior (potencia
//      completa con el pow_mod de derecha a izquierda): misma lista de
//      factores en el mismo orden, mismo rand_below siguiente y misma caché
//      FFT, en frío (cuerpo recién creado) y en caliente, con productos de c
//      irreducibles distintos de grado r, a ambos lados de las fronteras
//      (grado total 32-34, donde en frío un cuerpo con FFT vuelve al camino
//      original, y deg g = (r - 1)·(1,5·bits - 2), el límite del coste).
//   2. factor(): reconstruye la entrada y coincide con la factorización
//      conocida (los irreducibles con los que se construyó).
#include "alcp/alcp.hpp"
#include "check.hpp"

#include <algorithm>
#include <cstdio>
#include <string>
#include <vector>

using namespace alcp;

namespace {

// ------------------------------------------------- copia del algoritmo anterior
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

// equal_degree_split de las fases 1-8.
template <class F>
Poly<F> split_anterior(const Poly<F>& g, int r) {
    using P = Poly<F>;
    const F& K = g.field();
    const BigInt q = K.cardinality();
    const bool even_char = (K.characteristic() == 2);
    const unsigned long s = even_char ? (bit_length(q) - 1) : 0;
    for (int attempt = 0; attempt < P::kMaxSplitAttempts; ++attempt) {
        P a = P::random(K, g.degree() - 1) % g;
        if (a.degree() <= 0) continue;
        P b(K);
        if (!even_char) {
            const BigInt e = (ipow(q, static_cast<unsigned long>(r)) - 1) / 2;
            b = pow_mod_anterior(a, e, g) - P::one(K);
        } else {
            P trace = P::zero(K), cur = a;
            for (unsigned long i = 0; i < s * static_cast<unsigned long>(r); ++i) {
                trace = (trace + cur) % g;
                cur = (cur * cur) % g;
            }
            b = trace;
        }
        const P d = P::gcd(b, g);
        if (d.degree() > 0 && d.degree() < g.degree()) return d;
    }
    throw std::invalid_argument("split_anterior: sin factor propio");
}

// equal_degree de las fases 1-8.
template <class F>
std::vector<Poly<F>> equal_degree_anterior(const Poly<F>& f, int r) {
    using P = Poly<F>;
    std::vector<P> factors, stack;
    stack.push_back(f.monic());
    while (!stack.empty()) {
        P g = std::move(stack.back());
        stack.pop_back();
        if (g.degree() <= 0) continue;
        if (g.degree() == r) {
            factors.push_back(g.monic());
            continue;
        }
        const P d = split_anterior(g, r);
        stack.push_back(d);
        stack.push_back(g / d);
    }
    return factors;
}

// c irreducibles mónicos distintos de grado r (búsqueda aleatoria).
template <class F>
std::vector<Poly<F>> irreducibles(const F& K, int r, int c) {
    using P = Poly<F>;
    std::vector<P> v;
    while (static_cast<int>(v.size()) < c) {
        const P u = P::random(K, r).monic();
        if (!u.is_irreducible()) continue;
        if (std::find(v.begin(), v.end(), u) == v.end()) v.push_back(u);
    }
    return v;
}

// ¿Hay c irreducibles mónicos de grado r?  (Cota sencilla: q^r / r >= 2c.)
template <class F>
bool caben(const F& K, int r, int c) {
    return ipow(K.cardinality(), static_cast<unsigned long>(r)) >= BigInt(2L * r * c + 2);
}

template <class F>
bool mismas(const std::vector<Poly<F>>& a, const std::vector<Poly<F>>& b) {
    if (a.size() != b.size()) return false;
    for (std::size_t i = 0; i < a.size(); ++i)
        if (!(a[i] == b[i])) return false;
    return true;
}

// ------------------------------------------------ 1. equal_degree, en frío y en caliente
// La entrada se construye en un cuerpo auxiliar (la búsqueda de irreducibles
// llena su caché FFT y consume el generador) y se copia, coeficiente a
// coeficiente, a cuerpos recién creados con la misma semilla.
template <class F, class Crea>
void test_edf(Crea crea, const std::vector<std::pair<int, int>>& formas, const char* nombre) {
    using P = Poly<F>;
    unsigned semilla = 500;
    for (std::size_t caso = 0; caso < 4 * formas.size(); ++caso) {  // cuatro semillas por forma
        const auto [r, c] = formas[caso / 4];
        ++semilla;
        set_seed(semilla);
        const F K0 = crea();
        if (!caben(K0, r, c)) continue;
        P f0 = P::one(K0);
        for (const P& u : irreducibles(K0, r, c)) f0 = f0 * u;
        const auto coefs = f0.coeffs();

        // En frío.
        set_seed(semilla);
        const F K1 = crea();
        set_seed(semilla + 77777);
        const P f1(K1, coefs);
        const auto e1 = f1.equal_degree(r);
        const BigInt t1 = rand_below(BigInt(1000000007));
        const bool v1 = K1.fft_cache_.empty();

        set_seed(semilla);
        const F K2 = crea();
        set_seed(semilla + 77777);
        const P f2(K2, coefs);
        const auto e2 = equal_degree_anterior(f2, r);
        const BigInt t2 = rand_below(BigInt(1000000007));
        const bool v2 = K2.fft_cache_.empty();

        bool ok = mismas(e1, e2) && t1 == t2 && v1 == v2 && static_cast<int>(e1.size()) == c;

        // En caliente: el mismo cuerpo, con la caché FFT llena si admite FFT.
        if (fft::fft_exponent(K1, 64) >= 0) (void)fft::tables(K1, 6);
        set_seed(semilla + 99999);
        const auto e3 = f1.equal_degree(r);
        const BigInt t3 = rand_below(BigInt(1000000007));
        set_seed(semilla + 99999);
        const auto e4 = equal_degree_anterior(f1, r);
        const BigInt t4 = rand_below(BigInt(1000000007));
        ok = ok && mismas(e3, e4) && t3 == t4;

        // 2. factor(): los mismos irreducibles, cada uno una vez.
        const auto fac = f1.factor();
        bool okf = static_cast<int>(fac.factors.size()) == c;
        P prod = P::constant(K1, fac.leading);
        for (const auto& [u, e] : fac.factors) {
            okf = okf && e == 1 && u.degree() == r;
            prod = prod * u;
        }
        ok = ok && okf && prod == f1;

        if (!ok) std::printf("    caso: %s, r = %d, c = %d\n", nombre, r, c);
        CHECK_MSG(ok, nombre);
    }
}

}  // namespace

int main() {
    const BigInt m61 = (BigInt(1) << 61) - 1, m127 = (BigInt(1) << 127) - 1;
    // (grado r, número de factores c).  Incluye r = 1 (sin norma), grados
    // totales 32, 33 y 34 y trozos a ambos lados del límite del coste.
    const std::vector<std::pair<int, int>> muchas{
        {1, 2},  {1, 3},  {1, 7},  {1, 16}, {1, 33}, {2, 2},  {2, 3},  {2, 4},  {2, 5},  {2, 6},  {2, 9},
        {2, 16}, {2, 17}, {2, 25}, {3, 2},  {3, 3},  {3, 5},  {3, 11}, {4, 2},  {4, 3},  {4, 8},  {5, 2},
        {5, 4},  {6, 2},  {6, 3},  {7, 2},  {8, 2},  {8, 4},  {11, 3}, {16, 2}, {17, 2}, {20, 2}, {12, 4}};
    const std::vector<std::pair<int, int>> pocas{{1, 2}, {1, 6}, {2, 2}, {2, 3}, {2, 8}, {3, 2},
                                                 {3, 4}, {4, 2}, {5, 3}, {8, 2}, {11, 3}, {17, 2}};
    const std::vector<std::pair<int, int>> minimas{{1, 3}, {2, 2}, {2, 4}, {3, 3}, {5, 2}};

    for (unsigned long p : {3ul, 5ul, 7ul, 31ul, 101ul, 193ul, 257ul, 449ul, 641ul, 7681ul, 65537ul, 998244353ul}) {
        const std::string nombre = "EDF F_" + std::to_string(p) + " (Fp64)";
        test_edf<Fp64>([p] { return Fp64(p); }, muchas, nombre.c_str());
    }
    test_edf<Fp64>([m61] { return Fp64(m61); }, muchas, "EDF F_(2^61-1) (Fp64)");
    test_edf<Fp64>([] { return Fp64(2); }, pocas, "EDF F_2 (Fp64)");
    for (unsigned long p : {101ul, 193ul, 998244353ul}) {
        const std::string nombre = "EDF F_" + std::to_string(p) + " (Fp GMP)";
        test_edf<Fp>([p] { return Fp(BigInt(p)); }, pocas, nombre.c_str());
    }
    test_edf<Fp>([m127] { return Fp(m127); }, minimas, "EDF F_(2^127-1) (Fp GMP)");
    test_edf<FpN2>([m127] { return FpN2(m127); }, pocas, "EDF F_(2^127-1) (FpN2)");
    test_edf<Fq64>([] { return Fq64(Fp64(BigInt(3)), std::vector<BigInt>{1, 0, 1}); }, pocas, "EDF F_9");
    test_edf<Fq64>([] { return Fq64(BigInt(31), 2); }, pocas, "EDF F_961");
    test_edf<Fq64>([m61] { return Fq64(Fp64(m61), std::vector<BigInt>{1, 0, 1}); }, minimas, "EDF F_((2^61-1)^2)");
    test_edf<FqTab>([] { return FqTab(BigInt(256)); }, pocas, "EDF F_256 (FqTab)");
    test_edf<FqTab>([] { return FqTab(BigInt(3), 7); }, pocas, "EDF F_(3^7) (FqTab)");
    test_edf<FqTab>([] { return FqTab(BigInt(31), 2); }, pocas, "EDF F_961 (FqTab)");
    test_edf<FqSwar>([] { return FqSwar(BigInt(3), 30); }, minimas, "EDF F_(3^30) (FqSwar)");

    return check::summary("test_fase9_edf");
}
