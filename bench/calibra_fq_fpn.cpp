// calibra_fq_fpn.cpp — Extensiones F_(p^n) sobre FpN (fase 14): Fq (GMP) frente
// a FqT<FpN<N>> con el mismo p y el mismo módulo.
//
// Alterna las dos implementaciones dentro del mismo proceso y da el mínimo de
// 5 tandas y el cociente Fq / FqT<FpN> (> 1: gana FqT<FpN>).  Antes de medir
// comprueba que dan lo mismo (elementos, productos, mcd, factor con la misma
// semilla y estado del generador).
//
//   g++ -std=c++23 -O3 -Iinclude -Wa,-mbig-obj bench/calibra_fq_fpn.cpp -lgmpxx -lgmp -static -o build/calibra_fq_fpn.exe
#include "alcp/alcp.hpp"

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <string>
#include <vector>

using namespace alcp;
using reloj = std::chrono::steady_clock;

template <class Fn>
double mide(Fn&& f, double minimo = 0.03) {
    std::size_t reps = 1;
    while (true) {
        const auto t0 = reloj::now();
        for (std::size_t i = 0; i < reps; ++i) f();
        const double s = std::chrono::duration<double>(reloj::now() - t0).count();
        if (s >= minimo) return s * 1e9 / static_cast<double>(reps);
        reps = s <= 0 ? reps * 16 : std::max<std::size_t>(reps * 2, static_cast<std::size_t>(reps * minimo * 1.2 / s));
    }
}
template <class Fa, class Fb>
void compara(const std::string& nombre, Fa&& f, Fb&& g) {
    double a = 1e300, b = 1e300;
    for (int r = 0; r < 5; ++r) {
        a = std::min(a, mide(f));
        b = std::min(b, mide(g));
    }
    std::printf("  %-30s Fq GMP %11.1f ns   FqT<FpN> %11.1f ns   %5.2fx\n", nombre.c_str(), a, b, a / b);
    std::fflush(stdout);
}

volatile std::uint64_t sumidero = 0;

template <class BaseN>
void corre(const BigInt& p, const std::vector<BigInt>& mod, const char* nombre) {
    using A = Fq;
    using B = FqT<BaseN>;
    using PA = Poly<A>;
    using PB = Poly<B>;
    const A Ka(Fp(p), mod);
    const B Kb(BaseN(p), mod);
    std::printf("\n== %s, grado de extensión %zu ==\n", nombre, mod.size() - 1);
    set_seed(11);
    const BigInt q = Ka.cardinality();
    std::vector<BigInt> idx;
    for (int i = 0; i < 300; ++i) idx.push_back(rand_below(q));
    std::vector<A::Elem> xa;
    std::vector<typename B::Elem> xb;
    for (const auto& i : idx) xa.push_back(Ka.from_index(i)), xb.push_back(Kb.from_index(i));
    bool ok = true;
    for (int i = 0; i < 50; ++i) {
        ok = ok && Ka.to_index(Ka.mul(xa[i], xa[i + 1])) == Kb.to_index(Kb.mul(xb[i], xb[i + 1]));
        ok = ok && Ka.to_index(Ka.inv(xa[i])) == Kb.to_index(Kb.inv(xb[i]));
        ok = ok && Ka.to_index(Ka.add(xa[i], xa[i + 1])) == Kb.to_index(Kb.add(xb[i], xb[i + 1]));
    }
    std::size_t i = 0;
    auto ea = xa[0];
    auto eb = xb[0];
    compara("mul de elementos", [&] { ea = Ka.mul(ea, xa[i++ & 255]); }, [&] { eb = Kb.mul(eb, xb[i++ & 255]); });
    compara("add de elementos", [&] { ea = Ka.add(ea, xa[i++ & 255]); }, [&] { eb = Kb.add(eb, xb[i++ & 255]); });
    compara("inv de elementos", [&] { ea = Ka.inv(xa[i++ & 255]); }, [&] { eb = Kb.inv(xb[i++ & 255]); });
    auto pol = [&](std::size_t n, std::size_t desde) {
        std::vector<A::Elem> ca(xa.begin() + desde, xa.begin() + desde + n);
        std::vector<typename B::Elem> cb(xb.begin() + desde, xb.begin() + desde + n);
        return std::pair<PA, PB>(PA(Ka, ca), PB(Kb, cb));
    };
    auto mismo = [&](const PA& u, const PB& v) {
        if (u.coeffs().size() != v.coeffs().size()) return false;
        for (std::size_t k = 0; k < u.coeffs().size(); ++k)
            if (Ka.to_index(u.coeffs()[k]) != Kb.to_index(v.coeffs()[k])) return false;
        return true;
    };
    for (std::size_t n : {4u, 16u, 64u, 128u}) {
        auto [a, c] = pol(n, 0);
        auto [b, d] = pol(n, 130);
        ok = ok && mismo(a * b, c * d);
        compara("producto " + std::to_string(n) + " x " + std::to_string(n), [&] { sumidero = sumidero + (a * b).coeffs().size(); },
                [&] { sumidero = sumidero + (c * d).coeffs().size(); });
    }
    for (std::size_t n : {8u, 32u}) {
        auto [a, c] = pol(n + 1, 0);
        auto [b, d] = pol(n, 130);
        ok = ok && mismo(PA::gcd(a, b), PB::gcd(c, d)) && mismo(PA::gcd_ext(a, b).x, PB::gcd_ext(c, d).x);
        compara("gcd de grado " + std::to_string(n), [&] { sumidero = sumidero + PA::gcd(a, b).coeffs().size(); },
                [&] { sumidero = sumidero + PB::gcd(c, d).coeffs().size(); });
        compara("gcd_ext de grado " + std::to_string(n), [&] { sumidero = sumidero + PA::gcd_ext(a, b).x.coeffs().size(); },
                [&] { sumidero = sumidero + PB::gcd_ext(c, d).x.coeffs().size(); });
    }
    {
        auto [a, c] = pol(7, 0);
        set_seed(5);
        const auto fa = a.factor();
        const BigInt ta = rand_below(BigInt(1000003));
        set_seed(5);
        const auto fb = c.factor();
        const BigInt tb = rand_below(BigInt(1000003));
        ok = ok && fa.factors.size() == fb.factors.size() && ta == tb;
        for (std::size_t k = 0; ok && k < fa.factors.size(); ++k)
            ok = mismo(fa.factors[k].first, fb.factors[k].first) && fa.factors[k].second == fb.factors[k].second;
        compara("factor de grado 6",
                [&] {
                    set_seed(5);
                    sumidero = sumidero + a.factor().factors.size();
                },
                [&] {
                    set_seed(5);
                    sumidero = sumidero + c.factor().factors.size();
                });
        compara("is_irreducible de grado 6", [&] { sumidero = sumidero + (a.is_irreducible() ? 1 : 0); },
                [&] { sumidero = sumidero + (c.is_irreducible() ? 1 : 0); });
    }
    std::printf("  resultados %s\n", ok ? "iguales" : "¡¡DISTINTOS!!");
}

int main() {
    const BigInt m127 = (BigInt(1) << 127) - 1, p25519 = (BigInt(1) << 255) - 19;
    const BigInt p192 = (BigInt(1) << 192) - (BigInt(1) << 64) - 1;  // = 3 mod 4: x^2 + 1 es irreducible
    corre<FpN2>(m127, {BigInt(1), BigInt(0), BigInt(1)}, "F_((2^127-1)^2), FpN2");
    corre<FpN3>(p192, {BigInt(1), BigInt(0), BigInt(1)}, "F_((2^192-2^64-1)^2), FpN<3>");
    corre<FpN4>(p25519, {BigInt(p25519 - 2), BigInt(0), BigInt(1)}, "F_((2^255-19)^2), FpN<4>");
    corre<FpN4>(p25519, {BigInt(p25519 - 2), BigInt(0), BigInt(0), BigInt(0), BigInt(0), BigInt(0), BigInt(1)}, "F_((2^255-19)^6), FpN<4>");
    return 0;
}
