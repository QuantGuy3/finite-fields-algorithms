// calibra_fpn.cpp — FpN<3> y FpN<4> frente a Fp (GMP) con el mismo primo
// (fase 11).
//
// Para cada operación mide las dos implementaciones dentro del mismo proceso,
// alternándolas en cada ronda, y da el mínimo de las rondas y el cociente
// Fp / FpN (> 1: gana FpN).  Las dos deben dar el mismo resultado: se
// comprueba con una suma de control antes de medir.
//
// Primos: por defecto el r de 255 bits de BLS12-381 (N = 4) y 2^192 - 2^64 - 1
// (N = 3).  Con -DSOLO_N=4 o -DSOLO_N=3 se mide solo uno, y con
// -DSOLO_ELEMENTOS solo las operaciones de elementos.
//
// Sirve también para fijar los umbrales de Poly<FpN<N>> (producto escolar,
// Karatsuba y Kronecker por tamaño): ver la tabla «producto por algoritmo».
//
//   g++ -std=c++23 -O3 -Iinclude -Wa,-mbig-obj bench/calibra_fpn.cpp -lgmpxx -lgmp -static -o build/calibra_fpn.exe
#include "alcp/alcp.hpp"

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <string>
#include <vector>

using namespace alcp;
using reloj = std::chrono::steady_clock;

namespace {

// Tiempo por llamada (ns): repite f hasta pasar de `minimo` segundos.
template <class Fn>
double mide(Fn&& f, double minimo = 0.02) {
    std::size_t reps = 1;
    while (true) {
        const auto t0 = reloj::now();
        for (std::size_t i = 0; i < reps; ++i) f();
        const double s = std::chrono::duration<double>(reloj::now() - t0).count();
        if (s >= minimo) return s * 1e9 / static_cast<double>(reps);
        reps = s <= 0 ? reps * 16 : std::max<std::size_t>(reps * 2, static_cast<std::size_t>(reps * minimo * 1.2 / s));
    }
}

// Mínimo de `rondas` medidas alternadas de f (Fp) y g (FpN).
template <class Fa, class Fb>
void compara(const std::string& nombre, Fa&& f, Fb&& g, int rondas = 5) {
    double a = 1e300, b = 1e300;
    for (int r = 0; r < rondas; ++r) {
        a = std::min(a, mide(f));
        b = std::min(b, mide(g));
    }
    auto fmt = [](double ns) {
        char buf[32];
        if (ns < 1e3) std::snprintf(buf, sizeof buf, "%8.1f ns", ns);
        else if (ns < 1e6) std::snprintf(buf, sizeof buf, "%8.2f us", ns / 1e3);
        else std::snprintf(buf, sizeof buf, "%8.2f ms", ns / 1e6);
        return std::string(buf);
    };
    std::printf("  %-34s Fp %s   FpN %s   %5.2fx\n", nombre.c_str(), fmt(a).c_str(), fmt(b).c_str(), a / b);
    std::fflush(stdout);
}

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

std::vector<BigInt> enteros(Rng& R, const BigInt& p, std::size_t n) {
    std::vector<BigInt> v;
    for (std::size_t i = 0; i < n; ++i) v.push_back(R.below(p));
    if (v.back() == 0) v.back() = 1;
    return v;
}

template <std::size_t N>
std::vector<BigInt> big(const Poly<FpN<N>>& p) {
    std::vector<BigInt> r;
    for (const auto& c : p.coeffs()) r.push_back(p.field().to_bigint(c));
    return r;
}

volatile std::uint64_t sumidero = 0;

template <std::size_t N>
void corre(const BigInt& p, const char* nombre) {
    using FN = FpN<N>;
    using PG = Poly<Fp>;
    using PF = Poly<FN>;
    Fp G(p);
    FN F(p);
    Rng R{12345 + N};
    std::printf("\n== N = %zu, p = %s (%zu bits) ==\n", N, nombre, bit_length(p));

    // --- elementos --------------------------------------------------------
    const std::size_t M = 1024;
    const auto xi = enteros(R, p, M), yi = enteros(R, p, M);
    std::vector<typename FN::Elem> xf, yf;
    for (std::size_t i = 0; i < M; ++i) xf.push_back(F.from_int(xi[i])), yf.push_back(F.from_int(yi[i]));
    std::printf("elementos (por operación)\n");
    {
        std::size_t i = 0;
        BigInt accg = 1;
        auto accf = F.one();
        compara("mul", [&] { accg = G.mul(accg, xi[i++ & (M - 1)]); }, [&] { accf = F.mul(accf, xf[i++ & (M - 1)]); });
        compara("mul + add", [&] { accg = G.add(G.mul(accg, xi[i & (M - 1)]), yi[i & (M - 1)]); ++i; },
                [&] { accf = F.add(F.mul(accf, xf[i & (M - 1)]), yf[i & (M - 1)]); ++i; });
        compara("add", [&] { accg = G.add(accg, xi[i++ & (M - 1)]); }, [&] { accf = F.add(accf, xf[i++ & (M - 1)]); });
        compara("sub", [&] { accg = G.sub(accg, xi[i++ & (M - 1)]); }, [&] { accf = F.sub(accf, xf[i++ & (M - 1)]); });
        compara("inv", [&] { accg = G.inv(xi[i++ & (M - 1)]); }, [&] { accf = F.inv(xf[i++ & (M - 1)]); });
        const BigInt e = p - 2;
        compara("pow (exponente p - 2)", [&] { accg = G.pow(xi[i++ & (M - 1)], e); }, [&] { accf = F.pow(xf[i++ & (M - 1)], e); });
        // Producto escalar de 64 términos con el acumulador perezoso.
        typename Fp::Acc sg;
        typename FN::Acc sf;
        compara("acumulador: 64 fma + reduce",
                [&] {
                    G.acc_clear(sg);
                    for (std::size_t j = 0; j < 64; ++j) G.acc_fma(sg, xi[j], yi[j]);
                    accg = G.acc_reduce(sg);
                },
                [&] {
                    F.acc_clear(sf);
                    for (std::size_t j = 0; j < 64; ++j) F.acc_fma(sf, xf[j], yf[j]);
                    accf = F.acc_reduce(sf);
                });
        sumidero = sumidero + mpz_get_ui(accg.get_mpz_t()) + accf.w[0];
    }

#ifndef SOLO_ELEMENTOS
    // --- producto por algoritmo -------------------------------------------
    std::printf("producto por algoritmo (n x n coeficientes)\n");
    for (std::size_t n : {4u, 8u, 16u, 24u, 32u, 48u, 64u, 96u, 128u, 256u, 512u, 2048u}) {
        const auto ai = enteros(R, p, n), bi = enteros(R, p, n);
        const PG a = PG::from_ints(G, ai), b = PG::from_ints(G, bi);
        const PF fa = PF::from_ints(F, ai), fb = PF::from_ints(F, bi);
        if (big(fa * fb) != (a * b).coeffs()) std::printf("  !! producto distinto con n = %zu\n", n);
        const std::string t = "n = " + std::to_string(n);
        compara(t + " Auto", [&] { sumidero = sumidero + (a * b).coeffs().size(); }, [&] { sumidero = sumidero + (fa * fb).coeffs().size(); }, 3);
        if (n <= 512) {
            // Los tres algoritmos en FpN, para fijar los umbrales (la columna
            // «Fp» es aquí el mismo algoritmo en Fp).
            if (n <= 128)
                compara(t + " escolar", [&] { sumidero = sumidero + a.mul(b, MulAlgo::Schoolbook).coeffs().size(); },
                        [&] { sumidero = sumidero + fa.mul(fb, MulAlgo::Schoolbook).coeffs().size(); }, 3);
            if (n >= 16)
                compara(t + " Karatsuba", [&] { sumidero = sumidero + a.mul(b, MulAlgo::Karatsuba).coeffs().size(); },
                        [&] { sumidero = sumidero + fa.mul(fb, MulAlgo::Karatsuba).coeffs().size(); }, 3);
            compara(t + " Kronecker", [&] { sumidero = sumidero + a.mul(b, MulAlgo::Kronecker).coeffs().size(); },
                    [&] { sumidero = sumidero + fa.mul(fb, MulAlgo::Kronecker).coeffs().size(); }, 3);
        }
    }

    // --- operaciones de polinomios ----------------------------------------
    std::printf("polinomios\n");
    for (std::size_t n : {16u, 64u, 300u, 1000u}) {
        const auto ai = enteros(R, p, 2 * n), bi = enteros(R, p, n);
        const PG a = PG::from_ints(G, ai), b = PG::from_ints(G, bi);
        const PF fa = PF::from_ints(F, ai), fb = PF::from_ints(F, bi);
        const std::string t = "n = " + std::to_string(n);
        compara("divmod 2n / " + t, [&] { sumidero = sumidero + a.divmod(b).first.coeffs().size(); },
                [&] { sumidero = sumidero + fa.divmod(fb).first.coeffs().size(); }, 3);
        const auto ci = enteros(R, p, n);
        const PG c = PG::from_ints(G, ci);
        const PF fc = PF::from_ints(F, ci);
        if (big(PF::gcd(fb, fc)) != PG::gcd(b, c).coeffs()) std::printf("  !! gcd distinto con n = %zu\n", n);
        compara("gcd " + t, [&] { sumidero = sumidero + PG::gcd(b, c).coeffs().size(); },
                [&] { sumidero = sumidero + PF::gcd(fb, fc).coeffs().size(); }, 3);
        compara("gcd_ext " + t, [&] { sumidero = sumidero + PG::gcd_ext(b, c).x.coeffs().size(); },
                [&] { sumidero = sumidero + PF::gcd_ext(fb, fc).x.coeffs().size(); }, 3);
    }
    for (std::size_t n : {12u, 32u, 64u}) {
        auto mi = enteros(R, p, n + 1);
        mi.back() = 1;
        const PG m = PG::from_ints(G, mi);
        const PF fm = PF::from_ints(F, mi);
        const std::string t = "grado " + std::to_string(n);
        if (big(PF::pow_mod(PF::variable(F), p, fm)) != PG::pow_mod(PG::variable(G), p, m).coeffs())
            std::printf("  !! pow_mod distinto con n = %zu\n", n);
        compara("pow_mod x^p, " + t, [&] { sumidero = sumidero + PG::pow_mod(PG::variable(G), p, m).coeffs().size(); },
                [&] { sumidero = sumidero + PF::pow_mod(PF::variable(F), p, fm).coeffs().size(); }, 3);
        if (n <= 32) {
            compara("is_irreducible, " + t, [&] { sumidero = sumidero + (m.is_irreducible() ? 1 : 0); },
                    [&] { sumidero = sumidero + (fm.is_irreducible() ? 1 : 0); }, 3);
            compara("factor, " + t,
                    [&] {
                        set_seed(7);
                        sumidero = sumidero + m.factor().factors.size();
                    },
                    [&] {
                        set_seed(7);
                        sumidero = sumidero + fm.factor().factors.size();
                    },
                    3);
        }
    }
#endif  // SOLO_ELEMENTOS
}

}  // namespace

int main() {
#ifndef SOLO_N
#define SOLO_N 0
#endif
    if (SOLO_N == 0 || SOLO_N == 4)
        corre<4>(BigInt("52435875175126190479447740508185965837690552500527637822603658699938581184513"), "r de BLS12-381");
    if (SOLO_N == 0 || SOLO_N == 3)
        corre<3>((BigInt(1) << 192) - (BigInt(1) << 64) - 1, "2^192 - 2^64 - 1");
    return 0;
}
