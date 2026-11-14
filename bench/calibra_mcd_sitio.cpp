// calibra_mcd_sitio.cpp — Euclides en sitio en los cuerpos con acumulación
// perezosa que no son Fp64 (fase 10).
//
// Tres versiones del mcd de dos polinomios aleatorios de grados n y n - 1
// (cociente de grado 1 en casi todos los pasos), con implementaciones propias
// para que la medida no dependa de los parámetros de la librería:
//   * antes:   el bucle con polinomios, a % b en cada paso;
//   * exacto:  dos vectores que se intercambian y el paso exacto en sitio (una
//              inversión K.inv, dos productos y una reducción por coeficiente);
//   * sin inv: lo mismo con el paso l²·a - q·b (sin inversión, tres productos).
// Las tres deben dar el mismo mcd mónico.  Sirve para fijar
// Poly::param_euclides: el grado del divisor hasta el que conviene el paso sin
// inversión es la mitad del grado n en que «exacto» y «sin inv» se igualan, y
// si «exacto» no gana a «antes» (FqTab con n grande), el paso exacto en sitio
// no se usa.
//
//   g++ -std=c++23 -O3 -Iinclude bench/calibra_mcd_sitio.cpp -lgmpxx -lgmp -static -o build/calibra_mcd_sitio.exe
#include "alcp/alcp.hpp"

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <vector>

using namespace alcp;
using reloj = std::chrono::steady_clock;

template <class F>
Poly<F> mcd_antes(Poly<F> a, Poly<F> b) {
    while (!b.is_zero()) {
        Poly<F> r = a % b;
        a = std::move(b);
        b = std::move(r);
    }
    return a.is_zero() ? a : a.monic();
}

template <class F>
Poly<F> mcd_sitio(const Poly<F>& a, const Poly<F>& b, bool sin_inv) {
    using Elem = typename F::Elem;
    using Acc = typename F::Acc;
    const F& K = a.field();
    if (b.is_zero()) return a.is_zero() ? a : a.monic();
    std::vector<Elem> A(a.coeffs()), B(b.coeffs());
    int da = a.degree(), db = b.degree();
    Acc s;
    while (db >= 0) {
        if (da == db + 1 && db >= 1) {
            const std::size_t m = static_cast<std::size_t>(db);
            if (sin_inv) {
                const Elem l2 = K.mul(B[m], B[m]);
                const Elem c1 = K.neg(K.mul(B[m], A[m + 1]));
                const Elem c0 = K.sub(K.mul(A[m + 1], B[m - 1]), K.mul(B[m], A[m]));
                detail::con_acc_fma(K, [&](auto fma) {
                    for (std::size_t j = m; j-- > 0;) {
                        K.acc_clear(s);
                        fma(s, l2, A[j]);
                        if (j > 0) fma(s, c1, B[j - 1]);
                        fma(s, c0, B[j]);
                        A[j] = K.acc_reduce(s);
                    }
                });
            } else {
                const Elem inv = K.inv(B[m]);
                const Elem c1 = K.neg(K.mul(A[m + 1], inv));
                const Elem c0 = K.neg(K.mul(K.add(A[m], K.mul(c1, B[m - 1])), inv));
                detail::con_acc_fma(K, [&](auto fma) {
                    for (std::size_t j = m; j-- > 0;) {
                        K.acc_set(s, A[j]);
                        if (j > 0) fma(s, c1, B[j - 1]);
                        fma(s, c0, B[j]);
                        A[j] = K.acc_reduce(s);
                    }
                });
            }
            int d = db - 1;
            while (d >= 0 && K.is_zero(A[static_cast<std::size_t>(d)])) --d;
            std::swap(A, B);
            da = db;
            db = d;
        } else {
            const Poly<F> PA(K, std::vector<Elem>(A.begin(), A.begin() + (da + 1)));
            const Poly<F> PB(K, std::vector<Elem>(B.begin(), B.begin() + (db + 1)));
            const Poly<F> r = PA % PB;
            A = std::move(B);
            da = db;
            B = r.coeffs();
            db = r.degree();
        }
    }
    A.resize(static_cast<std::size_t>(da) + 1);
    return Poly<F>(K, std::move(A)).monic();
}

template <class Fn>
double mide_ns(Fn fn, int n) {
    double mejor = 1e300;
    for (int tanda = 0; tanda < 4; ++tanda) {
        int veces = 0;
        const auto t0 = reloj::now();
        double dt = 0;
        do {
            fn(veces & 7);
            ++veces;
            dt = std::chrono::duration<double, std::nano>(reloj::now() - t0).count();
        } while (dt < (n <= 64 ? 2.0e7 : 6.0e7) || veces < 3);
        mejor = std::min(mejor, dt / veces);
    }
    return mejor;
}

template <class F>
void calibrar(const F& K, const char* nombre, const std::vector<int>& grados) {
    using P = Poly<F>;
    std::printf("\n%s\n%5s %12s %12s %7s %12s %7s\n", nombre, "n", "antes ns", "exacto ns", "x", "sin inv ns", "x");
    for (int n : grados) {
        std::vector<P> as, bs;
        for (int i = 0; i < 8; ++i) {
            as.push_back(P::random(K, n));
            bs.push_back(P::random(K, n - 1));
            const P ref = mcd_antes(as[i], bs[i]);
            if (!(ref == mcd_sitio(as[i], bs[i], true)) || !(ref == mcd_sitio(as[i], bs[i], false)) ||
                !(ref == P::gcd(as[i], bs[i])))
                std::printf("  ¡MCD DISTINTO! n = %d\n", n);
        }
        volatile int s = 0;
        const double t1 = mide_ns([&](int i) { s = s + mcd_antes(as[i], bs[i]).degree(); }, n);
        const double t2 = mide_ns([&](int i) { s = s + mcd_sitio(as[i], bs[i], false).degree(); }, n);
        const double t3 = mide_ns([&](int i) { s = s + mcd_sitio(as[i], bs[i], true).degree(); }, n);
        std::printf("%5d %12.0f %12.0f %7.2f %12.0f %7.2f\n", n, t1, t2, t1 / t2, t3, t1 / t3);
    }
}

int main() {
    set_seed(20261113);
    const BigInt m61 = (BigInt(1) << 61) - 1, m127 = (BigInt(1) << 127) - 1;
    const BigInt p256("52435875175126190479447740508185965837690552500527637822603658699938581184513");
    const std::vector<int> G{2, 4, 8, 16, 32, 64, 128, 256, 380}, g{2, 4, 8, 16, 32, 64, 150};
#ifdef SOLO_FPN  // -DSOLO_FPN: solo FpN<4> y FpN<3> (fase 11)
    calibrar(FpN4(p256), "primo de 255 bits (FpN<4>)", {2, 4, 8, 16, 32, 64, 128, 192, 256, 380, 512});
    calibrar(FpN3((BigInt(1) << 192) - (BigInt(1) << 64) - 1), "2^192 - 2^64 - 1 (FpN<3>)",
             {2, 4, 8, 16, 32, 64, 128, 192, 256, 380, 512});
    return 0;
#endif
    {
        const FpN2 K(m127);
        calibrar(K, "F_(2^127-1) (FpN2)", G);
    }
    {
        const Fp K(p256);
        calibrar(K, "primo de 255 bits (Fp GMP)", {2, 4, 8, 16, 32, 64, 128, 300});
    }
    {
        const Fp K(BigInt(998244353));
        calibrar(K, "F_998244353 (Fp GMP)", g);
    }
    {
        const FqTab K(BigInt(256));
        calibrar(K, "F_256 (FqTab)", G);
    }
    {
        const FqTab K(BigInt(7), 4);
        calibrar(K, "F_(7^4) (FqTab)", G);
    }
    {
        const Fq64 K(Fp64(m61), std::vector<BigInt>{1, 0, 1});
        calibrar(K, "F_((2^61-1)^2) (Fq64)", g);
    }
    {
        const Fq64 K(Fp64(BigInt(3)), std::vector<BigInt>{1, 0, 1});
        calibrar(K, "F_9 (Fq64)", g);
    }
    {
        const FqSwar K(BigInt(3), 30);
        calibrar(K, "F_(3^30) (FqSwar)", {2, 4, 8, 16, 32});
    }
    return 0;
}
