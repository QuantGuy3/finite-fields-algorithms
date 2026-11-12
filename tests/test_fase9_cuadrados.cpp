// test_fase9_cuadrados.cpp — Fase 9: cuadrados de polinomios.
//
//   * mul_school(a, a) (el mismo objeto) aprovecha la simetría: c_i² y, para
//     j > i, 2·c_i·c_j.  Karatsuba lo hereda en su caso base.
//   * En característica 2 la regla Auto calcula a·a como Σ a_i² x^(2i).
//   * monic() y la división escolar no invierten un coeficiente principal 1,
//     y Reducer guarda el inverso del coeficiente principal del módulo.
//
// El producto es único: a·a debe coincidir con a·b cuando b es una COPIA de a
// (otro objeto: va por el bucle general), con todos los algoritmos.
//
//   1. a·a == a·copia(a) con Schoolbook, Karatsuba, Kronecker y Auto, en
//      tamaños de 1 a 600 coeficientes, con coeficientes aleatorios, todos a
//      p - 1 (cota de los acumuladores de 64 bits, incluida la frontera
//      2·(p-1)² < 2^64 con p = 3037000493) y dispersos.
//   2. Característica 2: además, a·a == Σ a_i² x^(2i) calculado aparte.
//   3. Divisores mónicos y no mónicos: divmod, %, monic, Reducer::reduce y
//      pow_mod frente a la división hecha con el inverso explícito.
#include "alcp/alcp.hpp"
#include "check.hpp"

#include <cstdio>
#include <string>
#include <vector>

using namespace alcp;

namespace {

// Polinomio de `len` coeficientes: 0 = aleatorio, 1 = todos al mismo valor
// aleatorio no nulo repetido (con Fp64, p - 1), 2 = disperso.
template <class F>
Poly<F> entrada(const F& K, int len, int modo) {
    using P = Poly<F>;
    if (modo == 0) return P::random(K, len - 1);
    std::vector<typename F::Elem> v;
    const auto alto = K.sub(K.zero(), K.one());  // -1: en F_p es p - 1
    for (int i = 0; i < len; ++i) {
        if (modo == 1) v.push_back(alto);
        else v.push_back((i % 5 == 0 || i == len - 1) ? K.random() : K.zero());
    }
    if (K.is_zero(v.back())) v.back() = K.one();
    return P(K, std::move(v));
}

template <class F>
void test_cuadrados(const F& K, const std::vector<int>& tams, const char* nombre) {
    using P = Poly<F>;
    const bool c2 = K.characteristic() == 2;
    for (int len : tams)
        for (int modo = 0; modo < 3; ++modo) {
            const P a = entrada(K, len, modo);
            const P b = a;  // copia: otro objeto, mismo valor
            const P ref = a.mul(b, MulAlgo::Schoolbook);
            bool ok = a.mul(a, MulAlgo::Schoolbook) == ref && a.mul(a, MulAlgo::Karatsuba) == ref &&
                      a.mul(b, MulAlgo::Karatsuba) == ref && a.mul(a, MulAlgo::Kronecker) == ref &&
                      a * a == ref && a * b == ref && a.pow(BigInt(2)) == ref;
            if (ok && c2) {
                std::vector<typename F::Elem> v(2 * a.coeffs().size() - 1, K.zero());
                for (std::size_t i = 0; i < a.coeffs().size(); ++i) v[2 * i] = K.mul(a.coeff(i), a.coeff(i));
                ok = P(K, std::move(v)) == ref;
            }
            // Potencias: cadenas de cuadrados y productos.
            if (ok && len <= 40) ok = a.pow(BigInt(5)) == ref.mul(ref, MulAlgo::Schoolbook).mul(b, MulAlgo::Schoolbook);
            if (!ok) std::printf("    caso: %s, %d coeficientes, modo %d\n", nombre, len, modo);
            CHECK_MSG(ok, nombre);
        }
}

// ------------------------------------------------ 3. divisores mónicos y no mónicos
template <class F>
void test_division(const F& K, const char* nombre) {
    using P = Poly<F>;
    for (int n : {1, 2, 5, 12, 40})
        for (int monico = 0; monico < 2; ++monico)
            for (int rep = 0; rep < 4; ++rep) {
                P m = P::random(K, n);
                if (monico) m = m.monic();
                const P a = P::random(K, 2 * n - 1 + rep);
                // División de referencia: con el inverso del coeficiente principal explícito.
                const auto [q0, r0] = a.divmod_school_inv(m, K.inv(m.lead()));
                const auto [q1, r1] = a.divmod_school(m);
                const typename P::Reducer red(m);
                const P ar = P::random(K, 2 * n - 1);  // el Reducer admite grado <= 2n - 1
                bool ok = q0 == q1 && r0 == r1 && a % m == r0 && a / m == q0 && q0 * m + r0 == a &&
                          red.reduce(ar) == ar % m && red.reduce(ar) == ar.divmod_school_inv(m, K.inv(m.lead())).second;
                // monic(): mónico, proporcional y, si ya lo era, el mismo polinomio.
                const P mm = m.monic();
                ok = ok && K.is_one(mm.lead()) && mm.scalar_mul(m.lead()) == m && mm.monic() == mm;
                if (monico) ok = ok && mm == m;
                // pow_mod con módulo no mónico y con el mónico asociado: mismo resto.
                ok = ok && P::pow_mod(ar, BigInt(37), m) == P::pow_mod(ar, BigInt(37), mm);
                if (!ok) std::printf("    caso: %s, grado %d, monico %d, rep %d\n", nombre, n, monico, rep);
                CHECK_MSG(ok, nombre);
            }
}

}  // namespace

int main() {
    const BigInt m61 = (BigInt(1) << 61) - 1, m127 = (BigInt(1) << 127) - 1;
    const BigInt gold = (BigInt(1) << 64) - (BigInt(1) << 32) + 1;
    const std::vector<int> todos{1, 2, 3, 4, 7, 8, 15, 16, 31, 32, 33, 34, 63, 64, 65, 100, 129, 257, 600};
    const std::vector<int> medios{1, 2, 3, 7, 16, 31, 32, 33, 65, 130};
    const std::vector<int> pocos{1, 2, 3, 8, 33, 40};
    set_seed(20261111);

    for (const char* ps : {"2", "3", "7", "101", "65521", "998244353", "3037000493", "4294967291", "4294967311",
                           "2305843009213693951", "4611686018427387847"}) {
        const Fp64 K{BigInt(ps)};
        const std::string nombre = std::string("F_") + ps + " (Fp64)";
        test_cuadrados(K, todos, ("cuadrados " + nombre).c_str());
        test_division(K, ("división " + nombre).c_str());
    }
    for (const BigInt& p : {BigInt(2), BigInt(3), BigInt(101), BigInt(998244353), m127}) {
        const Fp K(p);
        const std::string nombre = "F_" + p.get_str() + " (Fp GMP)";
        test_cuadrados(K, medios, ("cuadrados " + nombre).c_str());
        test_division(K, ("división " + nombre).c_str());
    }
    for (const BigInt& p : {gold, m127}) {
        const FpN2 K(p);
        const std::string nombre = "F_" + p.get_str() + " (FpN2)";
        test_cuadrados(K, medios, ("cuadrados " + nombre).c_str());
        test_division(K, ("división " + nombre).c_str());
    }
    {
        const Fq64 w4(Fp64(BigInt(2)), std::vector<BigInt>{1, 1, 1});
        const Fq64 w9(Fp64(BigInt(3)), std::vector<BigInt>{1, 0, 1});
        const Fq64 w961(BigInt(31), 2);
        const Fq64 wm61(Fp64(m61), std::vector<BigInt>{1, 0, 1});
        test_cuadrados(w4, medios, "cuadrados F_4 (Fq64)");
        test_cuadrados(w9, medios, "cuadrados F_9 (Fq64)");
        test_cuadrados(w961, medios, "cuadrados F_961 (Fq64)");
        test_cuadrados(wm61, pocos, "cuadrados F_((2^61-1)^2) (Fq64)");
        test_division(w4, "división F_4 (Fq64)");
        test_division(w9, "división F_9 (Fq64)");
        test_division(wm61, "división F_((2^61-1)^2) (Fq64)");
        const Fq g9(Fp(BigInt(3)), std::vector<BigInt>{1, 0, 1});
        test_cuadrados(g9, pocos, "cuadrados F_9 (Fq GMP)");
        test_division(g9, "división F_9 (Fq GMP)");
    }
    {
        const FqTab t256(BigInt(256)), t4096(BigInt(2), 12), t2187(BigInt(3), 7), t2401(BigInt(7), 4);
        test_cuadrados(t256, todos, "cuadrados F_256 (FqTab)");
        test_cuadrados(t4096, medios, "cuadrados F_(2^12) (FqTab)");
        test_cuadrados(t2187, todos, "cuadrados F_(3^7) (FqTab)");
        test_cuadrados(t2401, medios, "cuadrados F_(7^4) (FqTab)");
        test_division(t256, "división F_256 (FqTab)");
        test_division(t2187, "división F_(3^7) (FqTab)");
        const FqSwar s330(BigInt(3), 30), s217(BigInt(2), 17);
        test_cuadrados(s330, pocos, "cuadrados F_(3^30) (FqSwar)");
        test_cuadrados(s217, pocos, "cuadrados F_(2^17) (FqSwar)");
        test_division(s330, "división F_(3^30) (FqSwar)");
        test_division(s217, "división F_(2^17) (FqSwar)");
    }
    return check::summary("test_fase9_cuadrados");
}
