// calibra_reservas.cpp — ¿Cuánto tiempo se va en reservar memoria?
//
// Experimento de la fase 15.  Sustituye operator new y operator delete de este
// programa (y las funciones de memoria de GMP) por unas que, con el conmutador
// `rapido` puesto, sacan los bloques pequeños de listas libres por tamaño en
// lugar de pedirlos a malloc.  Cada operación se mide alternando los dos modos
// dentro del mismo proceso; el cociente es una COTA SUPERIOR de lo que se
// ganaría quitando las reservas de esa operación (elementos de FqT sin
// std::vector, operaciones en sitio, etc.).  No es una propuesta de asignador:
// las listas libres de aquí no son seguras con varios hilos (ejecútese con
// ALCP_THREADS=1) y nunca devuelven la memoria.
//
//   g++ -std=c++23 -O3 -Iinclude -Wa,-mbig-obj bench/calibra_reservas.cpp -lgmpxx -lgmp -static -o build/calibra_reservas.exe
//   ALCP_THREADS=1 build/calibra_reservas.exe
#include "alcp/alcp.hpp"

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <new>
#include <string>
#include <vector>

// ---------------------------------------------------------------- asignador
namespace reservas {
// Cabecera de 16 bytes delante de cada bloque (mantiene la alineación de 16):
// la clase de tamaño si el bloque puede ir a una lista libre, o 0.
struct Cabecera {
    std::uint64_t clase;
    std::uint64_t relleno;
};
constexpr std::size_t kGrano = 16, kClases = 129;  // bloques de 16 a 2048 bytes
inline bool rapido = false;
inline void* libres[kClases] = {};
inline std::uint64_t cuenta = 0;  // reservas pedidas (para el informe)

inline void* reservar(std::size_t n) {
    ++cuenta;
    const std::size_t c = (n + kGrano - 1) / kGrano;
    if (c != 0 && c < kClases) {
        if (rapido) {
            if (void* p = libres[c]) {
                std::memcpy(&libres[c], p, sizeof(void*));
                return p;
            }
        }
        auto* h = static_cast<Cabecera*>(std::malloc(sizeof(Cabecera) + c * kGrano));
        if (!h) throw std::bad_alloc();
        h->clase = c;
        return h + 1;
    }
    auto* h = static_cast<Cabecera*>(std::malloc(sizeof(Cabecera) + n));
    if (!h) throw std::bad_alloc();
    h->clase = 0;
    return h + 1;
}
inline void liberar(void* p) noexcept {
    if (!p) return;
    Cabecera* h = static_cast<Cabecera*>(p) - 1;
    if (rapido && h->clase != 0) {
        std::memcpy(p, &libres[h->clase], sizeof(void*));
        libres[h->clase] = p;
        return;
    }
    std::free(h);
}
inline void* gmp_reservar(std::size_t n) { return reservar(n); }
inline void gmp_liberar(void* p, std::size_t) { liberar(p); }
inline void* gmp_realocar(void* p, std::size_t viejo, std::size_t nuevo) {
    void* q = reservar(nuevo);
    std::memcpy(q, p, std::min(viejo, nuevo));
    liberar(p);
    return q;
}
}  // namespace reservas

void* operator new(std::size_t n) { return reservas::reservar(n); }
void* operator new[](std::size_t n) { return reservas::reservar(n); }
void operator delete(void* p) noexcept { reservas::liberar(p); }
void operator delete[](void* p) noexcept { reservas::liberar(p); }
void operator delete(void* p, std::size_t) noexcept { reservas::liberar(p); }
void operator delete[](void* p, std::size_t) noexcept { reservas::liberar(p); }

// ---------------------------------------------------------------- medida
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
// Mínimo de 5 tandas alternando malloc y listas libres; y reservas por llamada.
template <class Fn>
void compara(const std::string& nombre, Fn&& f) {
    double a = 1e300, b = 1e300;
    for (int r = 0; r < 5; ++r) {
        reservas::rapido = false;
        a = std::min(a, mide(f));
        reservas::rapido = true;
        b = std::min(b, mide(f));
    }
    reservas::rapido = false;
    const std::uint64_t c0 = reservas::cuenta;
    for (int i = 0; i < 16; ++i) f();
    const double por_llamada = static_cast<double>(reservas::cuenta - c0) / 16.0;
    std::printf("  %-28s malloc %11.1f ns   listas %11.1f ns   %5.2fx   %9.1f reservas (%5.1f ns cada una)\n", nombre.c_str(), a, b,
                a / b, por_llamada, por_llamada > 0 ? (a - b) / por_llamada : 0.0);
    std::fflush(stdout);
}

volatile std::uint64_t sumidero = 0;

template <class K>
void corre(const K& F, const char* nombre, int grado_factor) {
    using P = Poly<K>;
    using E = typename K::Elem;
    std::printf("\n== %s ==\n", nombre);
    set_seed(11);
    std::vector<E> x;
    for (int i = 0; i < 400; ++i) x.push_back(F.random());
    std::size_t i = 0;
    E e = x[0];
    compara("add de elementos", [&] { e = F.add(e, x[i++ & 255]); });
    compara("mul de elementos", [&] { e = F.mul(e, x[i++ & 255]); });
    auto pol = [&](std::size_t n, std::size_t desde) { return P(F, std::vector<E>(x.begin() + desde, x.begin() + desde + n)); };
    {
        const P a = pol(33, 0), b = pol(33, 130);
        compara("suma de grado 32", [&] { sumidero = sumidero + (a + b).coeffs().size(); });
    }
    for (std::size_t n : {4u, 16u, 64u}) {
        const P a = pol(n, 0), b = pol(n, 130);
        compara("producto " + std::to_string(n) + " x " + std::to_string(n), [&] { sumidero = sumidero + (a * b).coeffs().size(); });
    }
    for (std::size_t n : {8u, 32u}) {
        const P a = pol(2 * n + 1, 0), b = pol(n + 1, 130);
        compara("divmod " + std::to_string(2 * n) + " / " + std::to_string(n), [&] { sumidero = sumidero + a.divmod(b).second.coeffs().size(); });
    }
    for (std::size_t n : {8u, 32u, 128u}) {
        const P a = pol(n + 1, 0), b = pol(n, 130);
        compara("gcd de grado " + std::to_string(n), [&] { sumidero = sumidero + P::gcd(a, b).coeffs().size(); });
        compara("gcd_ext de grado " + std::to_string(n), [&] { sumidero = sumidero + P::gcd_ext(a, b).x.coeffs().size(); });
    }
    {
        const P a = pol(static_cast<std::size_t>(grado_factor) + 1, 0);
        const P m = pol(33, 200);
        compara("pow_mod x^q, módulo de grado 32", [&] { sumidero = sumidero + P::pow_mod(pol(2, 7), F.cardinality(), m).coeffs().size(); });
        compara("is_irreducible de grado " + std::to_string(grado_factor), [&] { sumidero = sumidero + (a.is_irreducible() ? 1 : 0); });
        compara("factor de grado " + std::to_string(grado_factor), [&] {
            set_seed(5);
            sumidero = sumidero + a.factor().factors.size();
        });
    }
}

int main() {
    mp_set_memory_functions(reservas::gmp_reservar, reservas::gmp_realocar, reservas::gmp_liberar);
    const BigInt m61 = (BigInt(1) << 61) - 1, m127 = (BigInt(1) << 127) - 1, p25519 = (BigInt(1) << 255) - 19;
    const BigInt m521 = (BigInt(1) << 521) - 1;
    const std::vector<BigInt> x2mas1{BigInt(1), BigInt(0), BigInt(1)};  // irreducible con p = 3 (mod 4)
    corre(Fq64(Fp64(m61), x2mas1), "Fq64, F_((2^61-1)^2)", 12);
    corre(Fq64(BigInt(101), 3), "Fq64, F_(101^3)", 12);
    corre(Fq64(BigInt(7), 6), "Fq64, F_(7^6)", 12);
    corre(FqN2(FpN2(m127), x2mas1), "FqN2, F_((2^127-1)^2)", 8);
    corre(FqN4(FpN4(p25519), std::vector<BigInt>{BigInt(p25519 - 2), BigInt(0), BigInt(1)}), "FqN4, F_((2^255-19)^2)", 6);
    corre(Fp64(m61), "Fp64, F_(2^61-1)", 24);
    corre(Fp64(BigInt(101)), "Fp64, F_101", 40);
    corre(FpN2(m127), "FpN2, F_(2^127-1)", 16);
    corre(Fp(m521), "Fp (GMP), F_(2^521-1)", 6);
    corre(Fq(Fp(m521), x2mas1), "Fq (GMP), F_((2^521-1)^2)", 4);
    return 0;
}
