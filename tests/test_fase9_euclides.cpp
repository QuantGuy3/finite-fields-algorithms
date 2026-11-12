// test_fase9_euclides.cpp — Fase 9: paso de Euclides sin inversión.
//
// Poly<Fp64>::gcd_classic_w sustituye, con cociente de grado 1 y divisor de
// grado moderado, el paso exacto (euclides::resto, con una inversión K.inv) por
// euclides::resto_sin_inv, que deja l²·(a mod b) con l = lc(b).  El mcd mónico
// debe ser idéntico.
//
//   1. Primitiva: resto_sin_inv == l² · resto, coeficiente a coeficiente y con
//      el mismo grado devuelto, en las tres rutas (AVX2 con p < 2^31, escalar
//      con p < 2^31 y Shoup de 64 bits con p >= 2^31), con entradas
//      aleatorias, con ceros, con todos los coeficientes a p - 1 y con
//      centinelas de memoria detrás de los vectores.
//   2. mcd: gcd y gcd_classic frente a una copia del bucle exacto y frente a
//      gcd_ext, con pares de grados (n, n - 1), (n, n) y (n, m), factor común,
//      divisibilidad exacta, entradas dispersas (cocientes de grado alto y
//      caídas de grado) y grados a ambos lados de euclides::sin_inv_max.
#include "alcp/alcp.hpp"
#include "check.hpp"

#include <cstdio>
#include <string>
#include <vector>

using namespace alcp;
using W = euclides::W;

namespace {

// Generador propio (no toca el global).
struct Rng {
    std::uint64_t s;
    std::uint64_t next() {
        s ^= s << 13;
        s ^= s >> 7;
        s ^= s << 17;
        return s;
    }
    W bajo(W p) { return static_cast<W>((static_cast<unsigned __int128>(next()) * p) >> 64); }
};

// ------------------------------------------------ 1. la primitiva
// modo: 0 = aleatorio, 1 = todo a p - 1, 2 = con muchos ceros.
void test_primitiva(const BigInt& pb, const char* nombre) {
    const Fp64 K(pb);
    const W p = K.modulus64();
    Rng R{0x9E3779B97F4A7C15ull ^ p};
    const W centinela = 0xDEADBEEFCAFEF00Dull;
    for (int db : {1, 2, 3, 5, 7, 8, 9, 11, 12, 15, 16, 17, 31, 32, 33, 64, 100, 257})
        for (int modo = 0; modo < 3; ++modo)
            for (int rep = 0; rep < 12; ++rep) {
                const int da = db + 1;
                auto coef = [&]() -> W {
                    if (modo == 1) return p - 1;
                    if (modo == 2 && (R.next() & 3) != 0) return 0;
                    return R.bajo(p);
                };
                std::vector<W> A(static_cast<std::size_t>(da) + 1 + 4), B(static_cast<std::size_t>(db) + 1 + 4);
                for (int i = 0; i <= da; ++i) A[static_cast<std::size_t>(i)] = coef();
                for (int i = 0; i <= db; ++i) B[static_cast<std::size_t>(i)] = coef();
                while (A[static_cast<std::size_t>(da)] == 0) A[static_cast<std::size_t>(da)] = 1 + R.bajo(p - 1);
                while (B[static_cast<std::size_t>(db)] == 0) B[static_cast<std::size_t>(db)] = 1 + R.bajo(p - 1);
                for (int i = 1; i <= 4; ++i) {
                    A[static_cast<std::size_t>(da + i)] = centinela;
                    B[static_cast<std::size_t>(db + i)] = centinela;
                }
                std::vector<W> E = A;  // exacto
                std::vector<W> S = A;  // sin inversión
                const std::vector<W> B0 = B;
                const W l = B[static_cast<std::size_t>(db)];
                const int ge = euclides::resto(E, da, B, db, K.inv(l), p, nullptr);
                const int gs = euclides::resto_sin_inv(S, da, B, db, p);
                const W l2 = K.mul(l, l);
                bool ok = ge == gs && B == B0;
                for (int i = 0; i <= da && ok; ++i)
                    ok = S[static_cast<std::size_t>(i)] == K.mul(l2, E[static_cast<std::size_t>(i)]) &&
                         S[static_cast<std::size_t>(i)] < p;
                for (int i = 1; i <= 4 && ok; ++i) ok = S[static_cast<std::size_t>(da + i)] == centinela;
                if (!ok) std::printf("    caso: %s, db = %d, modo %d, rep %d\n", nombre, db, modo, rep);
                CHECK_MSG(ok, nombre);
            }
}

// ------------------------------------------------ 2. el mcd
// Copia del bucle de gcd_classic_w anterior: siempre el paso exacto.
Poly<Fp64> mcd_exacto(const Poly<Fp64>& a, const Poly<Fp64>& b) {
    const Fp64& K = a.field();
    if (b.is_zero()) return a.is_zero() ? a : a.monic();
    const W p = K.modulus64();
    std::vector<W> A(a.coeffs()), B(b.coeffs());
    int da = a.degree(), db = b.degree();
    while (db >= 0) {
        const int dr = euclides::resto(A, da, B, db, K.inv(B[static_cast<std::size_t>(db)]), p, nullptr);
        std::swap(A, B);
        da = db;
        db = dr;
    }
    A.resize(static_cast<std::size_t>(da) + 1);
    return Poly<Fp64>(K, std::move(A)).monic();
}

void test_mcd(const BigInt& pb, const char* nombre) {
    using P = Poly<Fp64>;
    const Fp64 K(pb);
    auto comprueba = [&](const P& a, const P& b, const char* que) {
        const P ref = mcd_exacto(a, b);
        bool ok = P::gcd(a, b) == ref && P::gcd_classic(a, b) == ref && P::gcd(b, a) == mcd_exacto(b, a);
        if (ok && a.degree() <= 200 && !(a.is_zero() && b.is_zero())) ok = P::gcd_ext(a, b).g == ref;
        if (!ok) std::printf("    caso: %s, %s, grados %d y %d\n", nombre, que, a.degree(), b.degree());
        CHECK_MSG(ok, nombre);
    };
    const std::size_t T = euclides::sin_inv_max(K.modulus64());
    std::vector<int> grados{1, 2, 3, 7, 8, 9, 16, 17, 33, 64, 100, 130, 200};
    for (int d : {static_cast<int>(T) - 1, static_cast<int>(T), static_cast<int>(T) + 1, static_cast<int>(T) + 2,
                  static_cast<int>(T) + 40})
        if (d >= 1) grados.push_back(d);
    for (int n : grados) {
        comprueba(P::random(K, n), P::random(K, n - 1), "(n, n-1)");
        comprueba(P::random(K, n), P::random(K, n), "(n, n)");
        comprueba(P::random(K, n), P::random(K, n / 3), "(n, n/3)");
        // Factor común de grado ~n/4 y divisibilidad exacta.
        const P c = P::random(K, n / 4 + 1);
        comprueba(P::random(K, n) * c, P::random(K, n - 1) * c, "factor común");
        comprueba(P::random(K, n) * c, c, "divisible");
        comprueba(c * c, c, "cuadrado");
        // Dispersos: x^n - 1 y x^m - 1 (cocientes de grado alto, caídas de grado).
        const P uno = P::one(K);
        comprueba(P::monomial(K, static_cast<std::size_t>(n) + 12, K.one()) - uno,
                  P::monomial(K, static_cast<std::size_t>(n), K.one()) - uno, "x^a - 1, x^b - 1");
        comprueba(P::monomial(K, static_cast<std::size_t>(n) + 1, K.one()) + P::random(K, 1),
                  P::monomial(K, static_cast<std::size_t>(n), K.one()) + uno, "binomios");
        // f y su derivada (el mcd de is_squarefree y radical).
        const P f = P::random(K, n) * c * c;
        comprueba(f, f.derivative(), "f, f'");
    }
    comprueba(P::zero(K), P::random(K, 5), "(0, b)");
    comprueba(P::random(K, 5), P::zero(K), "(a, 0)");
    comprueba(P::zero(K), P::zero(K), "(0, 0)");
    comprueba(P::one(K), P::random(K, 9), "(1, b)");
}

}  // namespace

int main() {
    const BigInt m61 = (BigInt(1) << 61) - 1;
    const std::vector<std::pair<BigInt, std::string>> primos{
        {BigInt(2), "F_2"},
        {BigInt(3), "F_3"},
        {BigInt(17), "F_17"},
        {BigInt(31), "F_31"},
        {BigInt(101), "F_101"},
        {BigInt(4093), "F_4093"},
        {BigInt(65521), "F_65521"},
        {BigInt(1048573), "F_1048573"},
        {BigInt(998244353), "F_998244353"},
        {(BigInt(1) << 31) - 1, "F_(2^31-1)"},
        {BigInt("4294967311"), "F_4294967311"},
        {m61, "F_(2^61-1)"},
        {BigInt("4179340454199820289"), "F_(29·2^57+1)"},
        {BigInt("4611686018427387847"), "F_(2^62-57)"},
    };
    set_seed(20261111);
    for (const auto& [p, nombre] : primos) {
        test_primitiva(p, ("primitiva " + nombre).c_str());
        test_mcd(p, ("mcd " + nombre).c_str());
    }
    return check::summary("test_fase9_euclides");
}
