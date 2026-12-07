// calibra_ext_sitio.cpp — Euclides extendido en sitio en los cuerpos con
// acumulación perezosa que no son Fp64 (fase 12).
//
// Para cada cuerpo y cada grado n mide, con dos polinomios aleatorios de grados
// n y n - 1 (cociente de grado 1 en casi todos los pasos):
//   * original: Poly::gcd_ext_original, el bucle con polinomios;
//   * en sitio: Poly::gcd_ext_classic, que usa ext_en_sitio.
// Las dos deben dar lo mismo (se comprueba antes de medir).  Las medidas se
// alternan y se da la mejor de 5 tandas.
//
// Unidad: en Windows, miles de ciclos de CPU del propio hilo
// (QueryThreadCycleTime), que no cuentan el tiempo en que el sistema tiene el
// hilo parado.  Con el reloj de pared, las rachas de carga ajena de la máquina
// del proyecto multiplicaban por diez tramos enteros de la medida y no dejaban
// distinguir diferencias del 10 %.  En otros sistemas, microsegundos de reloj.
//
// El grado del divisor hasta el que se usa el paso sin inversión se fija al
// compilar, para comparar las dos variantes del paso con el mismo programa:
//   -DALCP_EXT_SININV_MAX=0        solo el paso exacto (una inversión por paso)
//   -DALCP_EXT_SININV_MAX=1000000  solo el paso sin inversión
//   (sin la macro)                 el valor de la librería
// El valor bueno para Poly::sin_inv_ext_max es la mitad del grado n en que las
// dos variantes se igualan (en un mcd de grado n el divisor recorre de n - 1 a
// 0).
//
// Antes de medir se hace un producto de 80 x 80 coeficientes: si el cuerpo
// tiene FFT, eso llena su caché y el camino en sitio se usa con cualquier grado
// (con la caché vacía y grado >= 63 se retira para no alterar el generador).
//
//   g++ -std=c++23 -O3 -Iinclude -Wa,-mbig-obj bench/calibra_ext_sitio.cpp -lgmpxx -lgmp -static -o build/calibra_ext_sitio.exe
#include "alcp/alcp.hpp"

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <vector>

#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#define NOMINMAX
#include <windows.h>
#endif

using namespace alcp;

#ifdef _WIN32
// Miles de ciclos consumidos por este hilo.
static double ahora() {
    ULONG64 c = 0;
    QueryThreadCycleTime(GetCurrentThread(), &c);
    return static_cast<double>(c) / 1e3;
}
static const char* kUnidad = "kciclos";
static const double kMinimo = 150000;  // 150 millones de ciclos por tanda (unos 50 ms)
#else
static double ahora() {
    return std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now().time_since_epoch()).count();
}
static const char* kUnidad = "us";
static const double kMinimo = 60000;
#endif

template <class Fn>
double medir_us(Fn&& fn) {
    int veces = 0;
    const double t0 = ahora();
    double dt = 0;
    do {
        fn(veces % 4);
        ++veces;
        dt = ahora() - t0;
    } while (dt < kMinimo || veces < 4);
    return dt / veces;
}

template <class F>
void calibrar(const F& K, const char* nombre, const std::vector<int>& grados) {
    using P = Poly<F>;
    (void)(P::random(K, 79) * P::random(K, 79));  // llena la caché FFT si el cuerpo la tiene
    std::printf("\n%s (%s)\n%6s %14s %14s %8s\n", nombre, kUnidad, "n", "original", "en sitio", "x");
    for (int n : grados) {
        std::vector<P> as, bs;
        for (int i = 0; i < 4; ++i) {
            as.push_back(P::random(K, n));
            bs.push_back(P::random(K, n - 1));
            const auto u = P::gcd_ext_original(as[i], bs[i]);
            const auto v = P::gcd_ext_classic(as[i], bs[i]);
            if (!(u.g == v.g && u.x == v.x && u.y == v.y)) std::printf("  ¡RESULTADO DISTINTO!\n");
        }
        double o = 1e300, s = 1e300;
        for (int tanda = 0; tanda < 5; ++tanda) {
            o = std::min(o, medir_us([&](int i) { (void)P::gcd_ext_original(as[i], bs[i]); }));
            s = std::min(s, medir_us([&](int i) { (void)P::gcd_ext_classic(as[i], bs[i]); }));
        }
        std::printf("%6d %14.1f %14.1f %8.2f\n", n, o, s, o / s);
        std::fflush(stdout);
    }
}

int main() {
    set_seed(20261115);
    const BigInt m61 = (BigInt(1) << 61) - 1, m127 = (BigInt(1) << 127) - 1;
    const BigInt p192 = (BigInt(1) << 192) - (BigInt(1) << 64) - 1;
    const BigInt p256("52435875175126190479447740508185965837690552500527637822603658699938581184513");
    const std::vector<int> G{4, 8, 16, 32, 64, 128, 256, 400}, g{4, 8, 16, 32, 64, 128};
    calibrar(FpN2(m127), "F_(2^127-1) (FpN2)", G);
    calibrar(FpN3(p192), "2^192 - 2^64 - 1 (FpN<3>)", G);
    calibrar(FpN4(p256), "primo de 255 bits (FpN<4>)", G);
    calibrar(Fp(p256), "primo de 255 bits (Fp GMP)", {4, 8, 16, 32, 64, 128, 256});
    calibrar(Fp((BigInt(1) << 521) - 1), "2^521 - 1 (Fp GMP)", {4, 8, 16, 32, 64, 128, 256});
    calibrar(Fp(BigInt(998244353)), "F_998244353 (Fp GMP)", g);
    calibrar(FqTab(BigInt(256)), "F_256 (FqTab)", G);
    calibrar(FqTab(BigInt(7), 4), "F_(7^4) (FqTab)", G);
    calibrar(Fq64(Fp64(m61), std::vector<BigInt>{1, 0, 1}), "F_((2^61-1)^2) (Fq64)", g);
    calibrar(Fq64(Fp64(BigInt(3)), std::vector<BigInt>{1, 0, 1}), "F_9 (Fq64)", G);
    calibrar(FqSwar(BigInt(3), 30), "F_(3^30) (FqSwar)", g);
    return 0;
}
