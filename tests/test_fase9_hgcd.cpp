// test_fase9_hgcd.cpp — Fase 9: umbrales de half-GCD de Poly<Fp64>::gcd.
//
// Los umbrales de entrada de gcd en half-GCD se recalibraron (8192 con NTT y
// p < 2^31, 1024 con NTT y p mayor, 4096-24576 sin NTT según los bits de p,
// 4096 / 6144 con p >= 2^31) y gcd deja de seguir con half-GCD por debajo del
// umbral de entrada.  El mcd es el mismo por los dos caminos: aquí se
// comprueba a ambos lados de cada umbral nuevo.
//
//   1. gcd == gcd_classic con pares de grados (n, n - 1), (n, n - 300),
//      (n/2, n), factor común grande y coeficientes a p - 1, con n justo por
//      debajo, en y por encima del umbral de cada clase de primo, y con 2n
//      (dos niveles).
//   2. Generador aleatorio en frío: gcd sobre un cuerpo recién creado no
//      consume el generador ni llena la caché FFT (como gcd_classic).
#include "alcp/alcp.hpp"
#include "check.hpp"

#include <cstdio>
#include <string>
#include <vector>

using namespace alcp;
using P = Poly<Fp64>;

namespace {

bool igual(const P& a, const P& b) { return P::gcd(a, b).coeffs() == P::gcd_classic(a, b).coeffs(); }

void test_umbral(const char* ps, const char* nombre, const std::vector<int>& grados) {
    const Fp64 K{BigInt(ps)};
    const std::uint64_t pm1 = K.modulus64() - 1;
    for (int n : grados) {
        bool ok = igual(P::random(K, n), P::random(K, n - 1));
        ok = ok && igual(P::random(K, n), P::random(K, n - 300));
        ok = ok && igual(P::random(K, n / 2), P::random(K, n));  // a < b
        const P g = P::random(K, n / 3);
        ok = ok && igual(g * P::random(K, n - n / 3), g * P::random(K, n - n / 3 - 5));  // mcd grande
        ok = ok && igual(P(K, std::vector<std::uint64_t>(static_cast<std::size_t>(n) + 1, pm1)), P::random(K, n - 1));
        if (!ok) std::printf("    caso: %s, grado %d\n", nombre, n);
        CHECK_MSG(ok, nombre);
    }
}

void test_rng(const char* ps, int n) {
    set_seed(777);
    const Fp64 K1{BigInt(ps)};
    const P a1 = P::random(K1, n), b1 = P::random(K1, n - 1);
    const P g1 = P::gcd(a1, b1);
    const bool v1 = K1.fft_cache_.empty();
    const BigInt t1 = rand_below(BigInt(1000000007));

    set_seed(777);
    const Fp64 K2{BigInt(ps)};
    const P a2 = P::random(K2, n), b2 = P::random(K2, n - 1);
    const P g2 = P::gcd_classic(a2, b2);
    const bool v2 = K2.fft_cache_.empty();
    const BigInt t2 = rand_below(BigInt(1000000007));

    CHECK_MSG(g1.coeffs() == g2.coeffs() && t1 == t2 && v1 && v2, (std::string("RNG gcd en frío p = ") + ps).c_str());
}

}  // namespace

int main() {
    set_seed(20261111);
    // Con NTT.
    test_umbral("998244353", "gcd F_998244353 (umbral 8192)", {1792, 4096, 8191, 8192, 8193, 16400});
    test_umbral("65537", "gcd F_65537 (umbral 8192)", {8191, 8192, 8200});
    test_umbral("4179340454199820289", "gcd F_(29·2^57+1) (umbral 1024)", {1023, 1024, 1025, 1792, 2100});
    // Sin NTT.
    test_umbral("101", "gcd F_101 (umbral 4096)", {768, 4095, 4096, 4097, 8200});
    test_umbral("65521", "gcd F_65521 (umbral 8192)", {8191, 8192, 8193});
    test_umbral("1048573", "gcd F_1048573 (umbral 12288)", {12287, 12288, 12289});
    test_umbral("2147483647", "gcd F_(2^31-1) (umbral 24576)", {24575, 24576});
    test_umbral("4294967311", "gcd F_4294967311 (umbral 4096)", {4095, 4096, 4097});
    test_umbral("2305843009213693951", "gcd F_(2^61-1) (umbral 6144)", {6143, 6144, 6145});

    for (const char* ps : {"998244353", "4179340454199820289", "101", "2305843009213693951"}) test_rng(ps, 8200);
    return check::summary("test_fase9_hgcd");
}
