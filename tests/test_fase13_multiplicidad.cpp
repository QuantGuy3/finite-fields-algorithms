// test_fase13_multiplicidad.cpp — Fase 13: multiplicidades de factor() a
// partir del cofactor.
//
// factor() calcula el radical g (producto de los factores irreducibles
// distintos), lo factoriza y busca la multiplicidad de cada factor.  Antes
// dividía f entero por cada factor; ahora usa w = f / g = c·∏ u^(e-1): la
// multiplicidad de u en f es 1 más su multiplicidad en w, y si f es libre de
// cuadrados (grado de g = grado de f) no divide nada.
//
// El resultado debe ser EXACTAMENTE el del flujo anterior, que se reproduce
// aquí con la API pública (radical, distinct_degree, equal_degree,
// multiplicity sobre f y el orden canónico): mismos factores, mismas
// multiplicidades, mismo orden y mismo estado del generador aleatorio.
//
// Casos: libres de cuadrados; multiplicidades 2 y 3; multiplicidades p, p + 1
// y 2p (la derivada pierde esos factores: es la rama delicada de radical());
// potencias p-ésimas puras f = h^p y f = h(x^p); potencias de un lineal;
// mezclas con muchos factores; constantes por todo lo anterior.
#include "alcp/alcp.hpp"
#include "check.hpp"

#include <algorithm>
#include <cstdio>
#include <string>
#include <vector>

using namespace alcp;

namespace {

// Copia del factor() anterior a la fase 13.
template <class F>
auto factor_anterior(const Poly<F>& f) {
    using P = Poly<F>;
    typename P::Factorization R;
    R.leading = f.lead();
    if (f.degree() == 0) return R;
    const P g = f.radical();
    std::vector<P> irreducibles;
    for (auto& [d, prod] : g.distinct_degree()) {
        auto part = prod.equal_degree(d);
        irreducibles.insert(irreducibles.end(), part.begin(), part.end());
    }
    for (auto& u : irreducibles) R.factors.emplace_back(u, f.multiplicity(u));
    std::sort(R.factors.begin(), R.factors.end(),
              [](const std::pair<P, int>& a, const std::pair<P, int>& b) { return P::canonical_less(a.first, b.first); });
    return R;
}

template <class P>
P potencia(const P& u, int e) {
    P r = P::one(u.field());
    for (int i = 0; i < e; ++i) r = r * u;
    return r;
}

template <class F>
void comprueba(const Poly<F>& f, unsigned long semilla, const char* nombre, const char* que) {
    using P = Poly<F>;
    const F& K = f.field();
    set_seed(semilla);
    const auto ant = factor_anterior(f);
    const BigInt t_ant = rand_below(BigInt(1000000007));
    set_seed(semilla);
    const auto nue = f.factor();
    const BigInt t_nue = rand_below(BigInt(1000000007));
    bool ok = ant.factors.size() == nue.factors.size() && K.eq(ant.leading, nue.leading) && t_ant == t_nue;
    P prod = P::one(K);
    int grado = 0;
    for (std::size_t i = 0; ok && i < nue.factors.size(); ++i) {
        const auto& [u, e] = nue.factors[i];
        ok = u == ant.factors[i].first && e == ant.factors[i].second;  // mismo factor, misma multiplicidad, mismo orden
        ok = ok && e >= 1 && f.multiplicity(u) == e;                    // y es la multiplicidad de verdad
        prod = prod * potencia(u, e);
        grado += e * u.degree();
    }
    ok = ok && grado == f.degree() && prod.scalar_mul(nue.leading) == f;
    if (!ok) std::printf("    caso: %s, %s, grado %d\n", nombre, que, f.degree());
    CHECK_MSG(ok, nombre);
}

// p = característica si cabe en un int razonable (para las multiplicidades
// múltiplo de p); 0 si es demasiado grande.
template <class F>
void test_cuerpo(const F& K, int p, const char* nombre) {
    using P = Poly<F>;
    unsigned long s = 1;
    auto mon = [&](int d) { return P::random(K, d).monic(); };
    const P x = P::variable(K), uno = P::one(K);
    for (int ronda = 0; ronda < 6; ++ronda) {
        const P a = mon(1 + ronda % 3), b = mon(2 + ronda % 4), c = mon(3), d = mon(5 + ronda);
        const P cte = P::random(K, 0);
        comprueba(a * b * c * d, s++, nombre, "producto de cuatro (casi siempre libre de cuadrados)");
        comprueba(mon(12 + ronda), s++, nombre, "aleatorio");
        comprueba(a * a * b, s++, nombre, "a^2 b");
        comprueba(a * a * a * b * b * c, s++, nombre, "a^3 b^2 c");
        comprueba(potencia(d, 2) * a, s++, nombre, "d^2 a");
        comprueba(potencia(a, 4) * potencia(b, 3) * potencia(c, 2) * d, s++, nombre, "a^4 b^3 c^2 d");
        if (!cte.is_zero()) comprueba(cte * a * a * b * c, s++, nombre, "constante por a^2 b c");
        comprueba(potencia(x + uno, 7), s++, nombre, "(x + 1)^7");
        comprueba(potencia(x, 5) * b, s++, nombre, "x^5 b");
        if (p > 0 && p <= 11) {
            comprueba(potencia(a, p), s++, nombre, "a^p");
            comprueba(potencia(a, p) * b, s++, nombre, "a^p b");
            comprueba(potencia(a, p + 1) * b * b, s++, nombre, "a^(p+1) b^2");
            comprueba(potencia(a, 2 * p) * potencia(b, p) * c, s++, nombre, "a^(2p) b^p c");
            comprueba(potencia(a * b, p) * potencia(c, 3), s++, nombre, "(ab)^p c^3");
            // h(x^p): todos los exponentes múltiplos de p.
            comprueba(c.compose(P::monomial(K, static_cast<std::size_t>(p), K.one())), s++, nombre, "h(x^p)");
            if (p <= 3) comprueba(potencia(a, p * p) * b, s++, nombre, "a^(p^2) b");
        }
    }
    // Grado 1 y polinomio irreducible repetido.
    comprueba(x + uno, s++, nombre, "x + 1");
    comprueba(potencia(x + uno, 2), s++, nombre, "(x + 1)^2");
    comprueba(P::random(K, 0) + x, s++, nombre, "lineal");
}

}  // namespace

int main() {
    const BigInt m61 = (BigInt(1) << 61) - 1, m127 = (BigInt(1) << 127) - 1;
    const BigInt p192 = (BigInt(1) << 192) - (BigInt(1) << 64) - 1;
    const BigInt p256("52435875175126190479447740508185965837690552500527637822603658699938581184513");
    set_seed(20261115);

    test_cuerpo(Fp64(BigInt(2)), 2, "F_2 (Fp64)");
    test_cuerpo(Fp64(BigInt(3)), 3, "F_3 (Fp64)");
    test_cuerpo(Fp64(BigInt(7)), 7, "F_7 (Fp64)");
    test_cuerpo(Fp64(BigInt(101)), 0, "F_101 (Fp64)");
    test_cuerpo(Fp64(BigInt(998244353)), 0, "F_998244353 (Fp64)");
    test_cuerpo(Fp64(m61), 0, "F_(2^61-1) (Fp64)");
    test_cuerpo(FpN2(m127), 0, "F_(2^127-1) (FpN2)");
    test_cuerpo(FpN3(p192), 0, "2^192-2^64-1 (FpN<3>)");
    test_cuerpo(FpN4(p256), 0, "r de BLS12-381 (FpN<4>)");
    test_cuerpo(Fp(BigInt(5)), 5, "F_5 (Fp GMP)");
    test_cuerpo(Fp(p256), 0, "primo de 255 bits (Fp GMP)");
    test_cuerpo(Fq64(Fp64(BigInt(2)), std::vector<BigInt>{1, 1, 1}), 2, "F_4 (Fq64)");
    test_cuerpo(Fq64(Fp64(BigInt(3)), std::vector<BigInt>{1, 0, 1}), 3, "F_9 (Fq64)");
    test_cuerpo(Fq(Fp(BigInt(7)), std::vector<BigInt>{1, 0, 1}), 7, "F_49 (Fq GMP)");
    test_cuerpo(FqTab(BigInt(256)), 2, "F_256 (FqTab)");
    test_cuerpo(FqTab(BigInt(7), 4), 7, "F_(7^4) (FqTab)");
    test_cuerpo(FqSwar(BigInt(3), 30), 3, "F_(3^30) (FqSwar)");
    return check::summary("test_fase13_multiplicidad");
}
