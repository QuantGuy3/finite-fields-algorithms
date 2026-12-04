// calibra_elem_fq.cpp — Elementos de FqT en línea (fase 15) frente a std::vector.
//
// Las dos representaciones no pueden convivir en una unidad de traducción (es
// el mismo tipo FqT<Base>), así que este fichero se compila DOS veces y se
// enlaza en un solo programa:
//   * con -DALCP_FQ_ELEM_VECTOR -Dalcp=alcp_vector: toda la librería queda en
//     el espacio de nombres alcp_vector, con los elementos como std::vector;
//   * con -DPRINCIPAL: la librería normal (elementos en línea) y main().
// main() alterna cada caso entre las dos copias (mínimo de 5 tandas) y da el
// cociente vector / en línea (> 1: gana en línea).  Antes comprueba que las dos
// dan lo mismo (huella de los resultados y estado del generador).
//
//   g++ -std=c++23 -O3 -Iinclude -Wa,-mbig-obj -DALCP_FQ_ELEM_VECTOR -Dalcp=alcp_vector -c bench/calibra_elem_fq.cpp -o build/elem_vector.o
//   g++ -std=c++23 -O3 -Iinclude -Wa,-mbig-obj -DPRINCIPAL -c bench/calibra_elem_fq.cpp -o build/elem_linea.o
//   g++ build/elem_linea.o build/elem_vector.o -lgmpxx -lgmp -static -o build/calibra_elem_fq.exe
//   ALCP_THREADS=1 build/calibra_elem_fq.exe
//
// Con -DALCP_FQ_ELEM_BYTES=n en la segunda compilación se mide otra capacidad
// en línea (32, 64, 128...).
#include "alcp/alcp.hpp"

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <functional>
#include <memory>
#include <string>
#include <vector>

// Un caso de medida: la operación y una huella de su resultado.
struct Caso {
    std::string nombre;
    std::function<void()> f;
    std::uint64_t huella = 0;
};

#ifdef ALCP_FQ_ELEM_VECTOR
#define REGISTRAR registrar_vector
#else
#define REGISTRAR registrar_linea
#endif

namespace {

using namespace alcp;

volatile std::uint64_t sumidero = 0;

// Huella de un elemento o de un polinomio: los índices en base p, mezclados.
template <class K>
std::uint64_t huella(const K& F, const typename K::Elem& e, std::uint64_t h = 1469598103934665603ULL) {
    const BigInt i = F.to_index(e);
    const std::size_t n = mpz_size(i.get_mpz_t());
    for (std::size_t k = 0; k < n; ++k) h = (h ^ mpz_getlimbn(i.get_mpz_t(), static_cast<mp_size_t>(k))) * 1099511628211ULL;
    return (h ^ n) * 1099511628211ULL;
}
template <class K>
std::uint64_t huella(const K& F, const Poly<K>& f) {
    std::uint64_t h = 1469598103934665603ULL ^ f.coeffs().size();
    for (const auto& c : f.coeffs()) h = huella(F, c, h);
    return h;
}

template <class K>
void casos(std::shared_ptr<const K> Fp_, const std::string& nombre, int grado_factor, std::vector<Caso>& out) {
    using P = Poly<K>;
    using E = typename K::Elem;
    const K& F = *Fp_;
    set_seed(11);
    auto x = std::make_shared<std::vector<E>>();
    for (int i = 0; i < 1100; ++i) x->push_back(F.random());
    auto pol = [&F, x](std::size_t n, std::size_t desde) { return P(F, std::vector<E>(x->begin() + desde, x->begin() + desde + n)); };
    auto anadir = [&](const std::string& op, std::function<void()> f, std::uint64_t h) {
        out.push_back({nombre + ": " + op, std::move(f), h});
    };
    {
        auto e = std::make_shared<E>((*x)[0]);
        auto i = std::make_shared<std::size_t>(0);
        anadir("add de elementos", [Fp_, x, e, i] { *e = Fp_->add(*e, (*x)[(*i)++ & 255]); }, huella(F, F.add((*x)[1], (*x)[2])));
        anadir("mul de elementos", [Fp_, x, e, i] { *e = Fp_->mul(*e, (*x)[(*i)++ & 255]); }, huella(F, F.mul((*x)[1], (*x)[2])));
        anadir("inv de elementos", [Fp_, x, e, i] { *e = Fp_->inv((*x)[(*i)++ & 255]); }, huella(F, F.inv((*x)[1])));
    }
    {
        auto a = std::make_shared<P>(pol(33, 0)), b = std::make_shared<P>(pol(33, 130));
        anadir("suma de grado 32", [Fp_, a, b] { sumidero = sumidero + (*a + *b).coeffs().size(); }, huella(F, *a + *b));
    }
    for (std::size_t n : {4u, 16u, 64u, 512u}) {
        auto a = std::make_shared<P>(pol(n, 0)), b = std::make_shared<P>(pol(n, 530));
        anadir("producto " + std::to_string(n) + " x " + std::to_string(n), [Fp_, a, b] { sumidero = sumidero + (*a * *b).coeffs().size(); },
               huella(F, *a * *b));
    }
    for (std::size_t n : {8u, 32u}) {
        auto a = std::make_shared<P>(pol(2 * n + 1, 0)), b = std::make_shared<P>(pol(n + 1, 130));
        anadir("divmod " + std::to_string(2 * n) + " / " + std::to_string(n),
               [Fp_, a, b] { sumidero = sumidero + a->divmod(*b).second.coeffs().size(); }, huella(F, a->divmod(*b).second));
    }
    for (std::size_t n : {8u, 32u, 128u}) {
        auto a = std::make_shared<P>(pol(n + 1, 0)), b = std::make_shared<P>(pol(n, 130));
        anadir("gcd de grado " + std::to_string(n), [Fp_, a, b] { sumidero = sumidero + P::gcd(*a, *b).coeffs().size(); },
               huella(F, P::gcd(*a, *b)));
        anadir("gcd_ext de grado " + std::to_string(n), [Fp_, a, b] { sumidero = sumidero + P::gcd_ext(*a, *b).x.coeffs().size(); },
               huella(F, P::gcd_ext(*a, *b).x) ^ huella(F, P::gcd_ext(*a, *b).y));
    }
    {
        auto a = std::make_shared<P>(pol(static_cast<std::size_t>(grado_factor) + 1, 0));
        auto m = std::make_shared<P>(pol(17, 200));
        auto b = std::make_shared<P>(pol(2, 7));
        anadir("pow_mod x^q, módulo de grado 16",
               [Fp_, b, m] { sumidero = sumidero + P::pow_mod(*b, Fp_->cardinality(), *m).coeffs().size(); },
               huella(F, P::pow_mod(*b, F.cardinality(), *m)));
        anadir("is_irreducible de grado " + std::to_string(grado_factor), [Fp_, a] { sumidero = sumidero + (a->is_irreducible() ? 1 : 0); },
               a->is_irreducible() ? 7 : 3);
        set_seed(5);
        const auto fac = a->factor();
        std::uint64_t h = fac.factors.size();
        for (const auto& [u, e] : fac.factors) h = (h * 31 + huella(F, u)) * 31 + static_cast<std::uint64_t>(e);
        // El estado del generador tras factorizar entra en la huella.
        h = h * 31 + mpz_get_ui(rand_below(BigInt(1000003)).get_mpz_t());
        anadir("factor de grado " + std::to_string(grado_factor),
               [Fp_, a] {
                   set_seed(5);
                   sumidero = sumidero + a->factor().factors.size();
               },
               h);
    }
}

}  // namespace

void REGISTRAR(std::vector<Caso>& out) {
    using namespace alcp;
    const BigInt m61 = (BigInt(1) << 61) - 1, m127 = (BigInt(1) << 127) - 1, p25519 = (BigInt(1) << 255) - 19;
    const BigInt p192 = (BigInt(1) << 192) - (BigInt(1) << 64) - 1;
    const std::vector<BigInt> x2mas1{BigInt(1), BigInt(0), BigInt(1)};  // irreducible con p = 3 (mod 4)
    set_seed(3);  // los módulos aleatorios, iguales en las dos copias
    casos(std::make_shared<const Fq64>(Fp64(m61), x2mas1), "Fq64 F_((2^61-1)^2)", 12, out);
    casos(std::make_shared<const Fq64>(BigInt(101), 3), "Fq64 F_(101^3)", 12, out);
    casos(std::make_shared<const Fq64>(BigInt(1000003), 4), "Fq64 F_(1000003^4)", 8, out);
    casos(std::make_shared<const Fq64>(BigInt(65537), 8), "Fq64 F_(65537^8)", 6, out);
    casos(std::make_shared<const Fq64>(BigInt(65537), 9), "Fq64 F_(65537^9), montón", 6, out);
    casos(std::make_shared<const FqSwar>(BigInt(7), 4), "FqSwar F_(7^4)", 16, out);
    casos(std::make_shared<const FqSwar>(BigInt(3), 30), "FqSwar F_(3^30), montón", 5, out);
    casos(std::make_shared<const FqN2>(FpN2(m127), x2mas1), "FqN2 F_((2^127-1)^2)", 8, out);
    casos(std::make_shared<const FqN2>(m127, 4), "FqN2 F_((2^127-1)^4)", 4, out);
    casos(std::make_shared<const FqN2>(m127, 5), "FqN2 F_((2^127-1)^5), montón", 4, out);
    casos(std::make_shared<const FqN3>(FpN3(p192), x2mas1), "FqN3 F_((2^192-2^64-1)^2)", 6, out);
    casos(std::make_shared<const FqN4>(FpN4(p25519), std::vector<BigInt>{BigInt(p25519 - 2), BigInt(0), BigInt(1)}), "FqN4 F_((2^255-19)^2)", 6,
          out);
}

#ifdef PRINCIPAL
void registrar_vector(std::vector<Caso>& out);

namespace {
using reloj = std::chrono::steady_clock;
double mide(const std::function<void()>& f, double minimo = 0.03) {
    std::size_t reps = 1;
    while (true) {
        const auto t0 = reloj::now();
        for (std::size_t i = 0; i < reps; ++i) f();
        const double s = std::chrono::duration<double>(reloj::now() - t0).count();
        if (s >= minimo) return s * 1e9 / static_cast<double>(reps);
        reps = s <= 0 ? reps * 16 : std::max<std::size_t>(reps * 2, static_cast<std::size_t>(static_cast<double>(reps) * minimo * 1.2 / s));
    }
}
}  // namespace

// Con un argumento, solo los casos cuyo nombre lo contiene.
int main(int argc, char** argv) {
    std::vector<Caso> vec, lin;
    registrar_vector(vec);
    registrar_linea(lin);
    if (argc > 1) {
        const std::string filtro = argv[1];
        auto fuera = [&](const Caso& c) { return c.nombre.find(filtro) == std::string::npos; };
        std::erase_if(vec, fuera);
        std::erase_if(lin, fuera);
    }
    std::printf("elemento de Fq64: %zu bytes (en línea hasta %zu coeficientes); de FqN2: %zu; de FqN3: %zu; de FqN4: %zu\n",
                sizeof(alcp::Fq64::Elem), alcp::detail::fq_elem_capacidad<std::uint64_t>, sizeof(alcp::FqN2::Elem), sizeof(alcp::FqN3::Elem),
                sizeof(alcp::FqN4::Elem));
    bool iguales = vec.size() == lin.size();
    std::string cuerpo;
    for (std::size_t k = 0; iguales && k < vec.size(); ++k) {
        if (vec[k].nombre != lin[k].nombre || vec[k].huella != lin[k].huella) {
            std::printf("¡¡DISTINTO!! %s\n", lin[k].nombre.c_str());
            iguales = false;
            break;
        }
        const std::string c = lin[k].nombre.substr(0, lin[k].nombre.find(':'));
        if (c != cuerpo) {
            cuerpo = c;
            std::printf("\n== %s ==\n", cuerpo.c_str());
        }
        double a = 1e300, b = 1e300;
        for (int r = 0; r < 5; ++r) {
            a = std::min(a, mide(vec[k].f));
            b = std::min(b, mide(lin[k].f));
        }
        std::printf("  %-34s vector %12.1f ns   en línea %12.1f ns   %5.2fx\n", lin[k].nombre.substr(c.size() + 2).c_str(), a, b, a / b);
        std::fflush(stdout);
    }
    std::printf("\nresultados %s\n", iguales ? "iguales" : "¡¡DISTINTOS!!");
    return iguales ? 0 : 1;
}
#endif
