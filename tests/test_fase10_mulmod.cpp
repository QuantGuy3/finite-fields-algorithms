// test_fase10_mulmod.cpp — Fase 10: producto modular fusionado.
//
// Reducer::mulmod(a, b) y mulmod_no_rng(a, b) calculan a·b mod m.  Con módulos
// pequeños lo hacen con el producto escolar y la división escolar sobre los
// mismos acumuladores perezosos (mulmod_fusion); si no, como antes
// (reduce(a * b)).  El resto es único: deben coincidir siempre.
//
//   1. mulmod == reduce(a * b) == (a * b) % m en todos los cuerpos, con módulos
//      de grado 1 a 40 (a ambos lados de cada límite de la fusión), mónicos y
//      no mónicos, y operandos aleatorios, de grado menor, nulos, constantes,
//      con todos los coeficientes a -1 (acumuladores al máximo), el mismo
//      objeto (cuadrado) y sin reducir (grado >= deg m: camino de antes).
//   2. El búfer del Reducer se reutiliza: llamadas seguidas con tamaños que
//      crecen y decrecen, y copias del Reducer, dan lo mismo.
//   3. Generador aleatorio en frío: mulmod no consume el generador ni llena la
//      caché FFT, igual que reduce(a * b), también con deg m = 32 y 33.
#include "alcp/alcp.hpp"
#include "check.hpp"

#include <cstdio>
#include <string>
#include <vector>

using namespace alcp;

namespace {

// Operando: 0 = aleatorio de grado n - 1, 1 = aleatorio de grado n/2,
// 2 = todos los coeficientes a -1, 3 = cero, 4 = constante, 5 = x^(n-1),
// 6 = sin reducir (grado n + 3).
template <class F>
Poly<F> operando(const F& K, int n, int tipo) {
    using P = Poly<F>;
    switch (tipo) {
        case 0: return P::random(K, n - 1);
        case 1: return P::random(K, n / 2);
        case 2: return P(K, std::vector<typename F::Elem>(static_cast<std::size_t>(n), K.sub(K.zero(), K.one())));
        case 3: return P::zero(K);
        case 4: return P::random(K, 0);
        case 5: return P::monomial(K, static_cast<std::size_t>(n - 1), K.one());
        default: return P::random(K, n + 3);
    }
}

template <class F>
void test_mulmod(const F& K, const std::vector<int>& grados, const char* nombre) {
    using P = Poly<F>;
    for (int n : grados)
        for (int monico = 0; monico < 2; ++monico) {
            P m = P::random(K, n);
            if (monico) m = m.monic();
            const typename P::Reducer red(m);
            const typename P::Reducer copia = red;  // comparte estado; búfer propio
            for (int ta = 0; ta < 7; ++ta)
                for (int tb = 0; tb < 7; ++tb) {
                    const P a = operando(K, n, ta), b = operando(K, n, tb);
                    const P ref = (a * b) % m;
                    bool ok = red.mulmod(a, b) == ref && red.mulmod_no_rng(a, b) == ref && red.reduce(a * b) == ref &&
                              copia.mulmod(b, a) == ref;
                    if (ta == tb) ok = ok && red.mulmod(a, a) == (a * a) % m && red.mulmod_no_rng(a, a) == (a * a) % m;
                    if (!ok) std::printf("    caso: %s, grado %d, monico %d, operandos %d y %d\n", nombre, n, monico, ta, tb);
                    CHECK_MSG(ok, nombre);
                }
        }
}

// Un mismo Reducer por tamaño, llamados en un orden que hace crecer y decrecer
// el número de acumuladores usados (el búfer no debe arrastrar valores).
template <class F>
void test_bufer(const F& K, const char* nombre) {
    using P = Poly<F>;
    const P m = P::random(K, 7).monic();
    const typename P::Reducer red(m);
    bool ok = true;
    for (int vuelta = 0; vuelta < 3; ++vuelta)
        for (int da : {6, 0, 3, 6, 1, 5, 2, 6, 0})
            for (int db : {6, 2, 0, 5}) {
                const P a = P::random(K, da), b = P::random(K, db);
                ok = ok && red.mulmod(a, b) == (a * b) % m && red.mulmod(a, a) == (a * a) % m;
            }
    CHECK_MSG(ok, nombre);
}

// En frío: mismo siguiente rand_below y misma caché FFT que reduce(a * b).
template <class F, class Crea>
void test_frio(Crea crea, const char* nombre) {
    using P = Poly<F>;
    unsigned semilla = 4000;
    for (int n : {2, 7, 16, 31, 32, 33, 40}) {
        set_seed(++semilla);
        const F K1 = crea();
        const P m1 = P::random(K1, n), a1 = P::random(K1, n - 1), b1 = P::random(K1, n - 1);
        const typename P::Reducer r1(m1);
        const P x1 = r1.mulmod(a1, b1), y1 = r1.mulmod(a1, a1);
        const BigInt t1 = rand_below(BigInt(1000000007));
        const bool v1 = K1.fft_cache_.empty();

        set_seed(semilla);
        const F K2 = crea();
        const P m2 = P::random(K2, n), a2 = P::random(K2, n - 1), b2 = P::random(K2, n - 1);
        const typename P::Reducer r2(m2);
        const P x2 = r2.reduce(a2 * b2), y2 = r2.reduce(a2 * a2);
        const BigInt t2 = rand_below(BigInt(1000000007));
        const bool v2 = K2.fft_cache_.empty();

        const bool ok = x1 == x2 && y1 == y2 && t1 == t2 && v1 == v2;
        if (!ok) std::printf("    caso: %s, grado %d\n", nombre, n);
        CHECK_MSG(ok, nombre);
    }
}

}  // namespace

int main() {
    const BigInt m61 = (BigInt(1) << 61) - 1, m127 = (BigInt(1) << 127) - 1;
    const BigInt gold = (BigInt(1) << 64) - (BigInt(1) << 32) + 1;
    const std::vector<int> todos{1, 2, 3, 4, 6, 7, 8, 9, 12, 13, 16, 17, 18, 19, 24, 31, 32, 33, 40};
    const std::vector<int> pocos{1, 2, 3, 7, 8, 16, 17, 32, 33};
    const std::vector<int> minimos{1, 2, 5, 7, 8, 12};
    set_seed(20261112);

    for (const char* ps : {"2", "3", "7", "101", "65521", "65537", "1048573", "998244353", "4294967291", "4294967311",
                           "2305843009213693951", "4611686018427387847"}) {
        const Fp64 K{BigInt(ps)};
        const std::string nombre = std::string("F_") + ps + " (Fp64)";
        test_mulmod(K, todos, ("mulmod " + nombre).c_str());
        test_bufer(K, ("búfer " + nombre).c_str());
    }
    for (const BigInt& p : {BigInt(2), BigInt(101), BigInt(998244353), m127}) {
        const Fp K(p);
        const std::string nombre = "F_" + p.get_str() + " (Fp GMP)";
        test_mulmod(K, pocos, ("mulmod " + nombre).c_str());
        test_bufer(K, ("búfer " + nombre).c_str());
    }
    for (const BigInt& p : {gold, m127}) {
        const FpN2 K(p);
        const std::string nombre = "F_" + p.get_str() + " (FpN2)";
        test_mulmod(K, pocos, ("mulmod " + nombre).c_str());
        test_bufer(K, ("búfer " + nombre).c_str());
    }
    {
        const Fq64 w4(Fp64(BigInt(2)), std::vector<BigInt>{1, 1, 1});
        const Fq64 w9(Fp64(BigInt(3)), std::vector<BigInt>{1, 0, 1});
        const Fq64 w961(BigInt(31), 2);
        const Fq64 wm61(Fp64(m61), std::vector<BigInt>{1, 0, 1});
        test_mulmod(w4, pocos, "mulmod F_4 (Fq64)");
        test_mulmod(w9, pocos, "mulmod F_9 (Fq64)");
        test_mulmod(w961, pocos, "mulmod F_961 (Fq64)");
        test_mulmod(wm61, pocos, "mulmod F_((2^61-1)^2) (Fq64)");
        test_bufer(w9, "búfer F_9 (Fq64)");
        test_bufer(wm61, "búfer F_((2^61-1)^2) (Fq64)");
        const Fq g9(Fp(BigInt(3)), std::vector<BigInt>{1, 0, 1});
        test_mulmod(g9, minimos, "mulmod F_9 (Fq GMP)");
        test_bufer(g9, "búfer F_9 (Fq GMP)");
    }
    {
        const FqTab t256(BigInt(256)), t2187(BigInt(3), 7), t2401(BigInt(7), 4);
        test_mulmod(t256, todos, "mulmod F_256 (FqTab)");
        test_mulmod(t2187, pocos, "mulmod F_(3^7) (FqTab)");
        test_mulmod(t2401, pocos, "mulmod F_(7^4) (FqTab)");
        test_bufer(t256, "búfer F_256 (FqTab)");
        test_bufer(t2401, "búfer F_(7^4) (FqTab)");
        const FqSwar s330(BigInt(3), 30), s217(BigInt(2), 17);
        test_mulmod(s330, minimos, "mulmod F_(3^30) (FqSwar)");
        test_mulmod(s217, minimos, "mulmod F_(2^17) (FqSwar)");
        test_bufer(s330, "búfer F_(3^30) (FqSwar)");
    }

    for (unsigned long p : {101ul, 193ul, 257ul, 65537ul, 998244353ul}) {
        const std::string nombre = "frío F_" + std::to_string(p) + " (Fp64)";
        test_frio<Fp64>([p] { return Fp64(p); }, nombre.c_str());
    }
    test_frio<Fp64>([m61] { return Fp64(m61); }, "frío F_(2^61-1) (Fp64)");
    test_frio<Fp>([] { return Fp(BigInt(998244353)); }, "frío F_998244353 (Fp GMP)");
    test_frio<Fp>([] { return Fp(BigInt(193)); }, "frío F_193 (Fp GMP)");
    test_frio<FpN2>([gold] { return FpN2(gold); }, "frío F_(2^64-2^32+1) (FpN2)");
    test_frio<Fq64>([] { return Fq64(BigInt(31), 2); }, "frío F_961 (Fq64)");
    test_frio<FqTab>([] { return FqTab(BigInt(31), 2); }, "frío F_961 (FqTab)");

    return check::summary("test_fase10_mulmod");
}
