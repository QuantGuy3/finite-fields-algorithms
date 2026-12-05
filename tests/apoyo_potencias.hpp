// Batería de cuerpos común a los tests de potencias módulo m (test_fase9_powx y
// test_fase9_ventana).  Cada test pone sus comprobaciones (caliente y frío) y
// sus listas de primos y de grados; aquí solo se recorren los cuerpos, siempre
// en el mismo orden, para que el generador global se consuma igual.
#pragma once
#include "alcp/alcp.hpp"

#include <string>
#include <vector>

namespace apoyo {

// Qué exponentes se prueban: solo los cortos, o también los de muchos bits.
enum class Exponentes { cortos, largos };

// Sección 2 (caché FFT llena): Fp64 de los primos dados y de 2^61 - 1 con los
// grados finos; el resto de cuerpos, con los grados pocos.
struct PautaCaliente {
    std::vector<unsigned long> primos;  // Fp64, en este orden
    std::vector<int> finos, pocos;
    std::vector<int> grados_swar;  // F_(3^30) (FqSwar)
};

// Sección 3 (generador en frío): Fp64 y Fp de los primos dados, y el resto de
// cuerpos con los grados pocos y exponentes cortos.
struct PautaFria {
    std::vector<unsigned long> primos64;  // Fp64, en este orden
    std::vector<int> grados64;
    Exponentes exponentes64;
    std::vector<unsigned long> primos_gmp;  // Fp (GMP), en este orden
    std::vector<int> pocos;
};

// prueba(K, grados, exponentes, nombre) por cada cuerpo de la sección 2.
template <class Prueba>
void cuerpos_calientes(Prueba&& prueba, const PautaCaliente& u) {
    using namespace alcp;
    const BigInt m61 = (BigInt(1) << 61) - 1, m127 = (BigInt(1) << 127) - 1;
    const BigInt gold = (BigInt(1) << 64) - (BigInt(1) << 32) + 1;  // 2^64 - 2^32 + 1
    // Construir Fp64 no consume el generador: da igual hacerlo dentro del bucle.
    for (unsigned long p : u.primos) {
        const std::string nombre = "caliente F_" + std::to_string(p);
        prueba(Fp64(p), u.finos, Exponentes::largos, nombre.c_str());
    }
    prueba(Fp64(m61), u.finos, Exponentes::largos, "caliente F_(2^61-1)");
    const Fp g101(BigInt(101)), gntt(BigInt(998244353)), g127(m127);
    prueba(g101, u.pocos, Exponentes::cortos, "caliente F_101 (Fp GMP)");
    prueba(gntt, u.pocos, Exponentes::cortos, "caliente F_998244353 (Fp GMP)");
    prueba(g127, u.pocos, Exponentes::cortos, "caliente F_(2^127-1) (Fp GMP)");
    const FpN2 n127(m127), ngold(gold);
    prueba(n127, u.pocos, Exponentes::cortos, "caliente F_(2^127-1) (FpN2)");
    prueba(ngold, u.pocos, Exponentes::cortos, "caliente F_(2^64-2^32+1) (FpN2)");
    const Fq64 w9(Fp64(BigInt(3)), std::vector<BigInt>{1, 0, 1});
    prueba(w9, u.pocos, Exponentes::cortos, "caliente F_9");
    const Fq64 w961(BigInt(31), 2);
    prueba(w961, u.pocos, Exponentes::cortos, "caliente F_961");
    const FqTab t256(BigInt(256)), t2187(BigInt(3), 7);
    prueba(t256, u.pocos, Exponentes::cortos, "caliente F_256 (FqTab)");
    prueba(t2187, u.pocos, Exponentes::cortos, "caliente F_(3^7) (FqTab)");
    const FqSwar s330(BigInt(3), 30);
    prueba(s330, u.grados_swar, Exponentes::cortos, "caliente F_(3^30) (FqSwar)");
}

// prueba(crea, grados, exponentes, nombre) por cada cuerpo de la sección 3;
// crea() construye el cuerpo (la prueba lo crea varias veces, en frío).
template <class Prueba>
void cuerpos_frios(Prueba&& prueba, const PautaFria& u) {
    using namespace alcp;
    const BigInt m61 = (BigInt(1) << 61) - 1, m127 = (BigInt(1) << 127) - 1;
    const BigInt gold = (BigInt(1) << 64) - (BigInt(1) << 32) + 1;
    for (unsigned long p : u.primos64) {
        const std::string nombre = "frío F_" + std::to_string(p) + " (Fp64)";
        prueba([p] { return Fp64(p); }, u.grados64, u.exponentes64, nombre.c_str());
    }
    prueba([m61] { return Fp64(m61); }, u.grados64, u.exponentes64, "frío F_(2^61-1) (Fp64)");
    for (unsigned long p : u.primos_gmp) {
        const std::string nombre = "frío F_" + std::to_string(p) + " (Fp GMP)";
        prueba([p] { return Fp(BigInt(p)); }, u.pocos, Exponentes::cortos, nombre.c_str());
    }
    const auto& g = u.pocos;
    const auto c = Exponentes::cortos;
    prueba([gold] { return Fp(gold); }, g, c, "frío F_(2^64-2^32+1) (Fp GMP)");
    prueba([m127] { return Fp(m127); }, g, c, "frío F_(2^127-1) (Fp GMP)");
    prueba([gold] { return FpN2(gold); }, g, c, "frío F_(2^64-2^32+1) (FpN2)");
    prueba([m127] { return FpN2(m127); }, g, c, "frío F_(2^127-1) (FpN2)");
    prueba([] { return Fq64(Fp64(BigInt(3)), std::vector<BigInt>{1, 0, 1}); }, g, c, "frío F_9");
    prueba([] { return Fq64(BigInt(31), 2); }, g, c, "frío F_961");
    prueba([] { return Fq64(BigInt(193), 2); }, g, c, "frío F_(193^2)");
    prueba([] { return FqTab(BigInt(256)); }, g, c, "frío F_256 (FqTab)");
    prueba([] { return FqTab(BigInt(31), 2); }, g, c, "frío F_961 (FqTab)");
}

}  // namespace apoyo
