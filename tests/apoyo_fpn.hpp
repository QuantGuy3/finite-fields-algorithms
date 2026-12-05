// Contrato común de FpN<N> frente a Fp (GMP), compartido por test_fase7_fpn
// (FpN<2>) y test_fase11_fpn (FpN<3> y FpN<4>): cada prueba hace la misma
// operación en los dos cuerpos y compara los resultados convertidos a BigInt.
//
// Lo que cambia entre los dos tests lo da un perfil, una clase con:
//   using Cuerpo = FpN<N>;            el cuerpo que se compara con Fp
//   using Generador = ...;            el generador propio de los casos
//   static std::string etiqueta(p);   sufijo de los mensajes
//   static std::vector<int> grados(Tamano);         grados de la sección 4
//   static std::vector<int> grados_factor(Tamano);  grados de factor()
//   static Tamanos productos_en_frio();    tamaños (na, nb) de la sección 5b
//   static Tamanos divisiones_en_frio();   tamaños (na, nb) de la sección 5c
// y, si el test los quiere, dos puntos de extensión con comprobaciones propias:
//   static void tras_pow_mod(G, F, b, fb, k, tag);      en cada grado
//   static void con_grados_grandes(a, c, fa, fb, tag);  con Tamano::grande
//
// El orden de las comprobaciones y el consumo de los dos generadores (el
// propio y el de la librería, set_seed/rand_below) son los de antes de
// compartir el código: no reordenar.
#pragma once
#include "alcp/alcp.hpp"
#include "apoyo.hpp"
#include "check.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

namespace apoyo {

inline BigInt pot2(unsigned k) { return BigInt(1) << k; }

// «grande» añade los grados por encima de los umbrales de half-GCD, Kronecker
// y Newton (más lento: solo en algunos primos).
enum class Tamano { normal, grande };

// Pares (na, nb) de longitudes de los dos factores.
using Tamanos = std::vector<std::pair<std::size_t, std::size_t>>;

// Los grados de base y, con Tamano::grande, también los de grandes (al final).
inline std::vector<int> grados_segun(Tamano tamano, std::vector<int> base, const std::vector<int>& grandes) {
    if (tamano == Tamano::grande) base.insert(base.end(), grandes.begin(), grandes.end());
    return base;
}

// ---------------------------------------------------------------------------
// 1. Elementos: piezas que componen test_elementos de cada test
// ---------------------------------------------------------------------------

// Operandos extremos (0, 1, 2, p - 2, p - 1, (p ± 1)/2, y 2^k y 2^k - 1 para
// cada k de ks por debajo de los bits de p) seguidos de 300 aleatorios.
template <class Rng>
std::vector<BigInt> operandos_de_prueba(const BigInt& p, const std::vector<unsigned>& ks, Rng& R) {
    std::vector<BigInt> xs = {BigInt(0), BigInt(1), BigInt(2) % p, p - 2, p - 1, (p - 1) / 2, (p + 1) / 2};
    for (unsigned k : ks)
        if (alcp::bit_length(p) > k) xs.push_back(pot2(k) % p), xs.push_back((pot2(k) - 1) % p);
    for (int i = 0; i < 300; ++i) xs.push_back(R.below(p));
    return xs;
}

// to_bigint, to_string, add, sub (en los dos sentidos), neg, mul y cuadrado.
template <class K>
bool aritmetica_igual(const K& F, const alcp::Fp& G, const typename K::Elem& a, const typename K::Elem& b,
                      const BigInt& x, const BigInt& y) {
    return F.to_bigint(a) == x && F.to_string(a) == G.to_string(x) && F.to_bigint(F.add(a, b)) == G.add(x, y) &&
           F.to_bigint(F.sub(a, b)) == G.sub(x, y) && F.to_bigint(F.sub(b, a)) == G.sub(y, x) &&
           F.to_bigint(F.neg(a)) == G.neg(x) && F.to_bigint(F.mul(a, b)) == G.mul(x, y) &&
           F.to_bigint(F.mul(a, a)) == G.mul(x, x);
}

// is_zero, is_one y, si y no es cero, inv y div.
template <class K>
bool ceros_e_inversos_iguales(const K& F, const alcp::Fp& G, const typename K::Elem& a, const typename K::Elem& b,
                              const BigInt& x, const BigInt& y) {
    const bool ok = F.is_zero(a) == G.is_zero(x) && F.is_one(a) == G.is_one(x);
    if (y == 0) return ok;
    return ok && F.to_bigint(F.inv(b)) == G.inv(y) && F.to_bigint(F.div(a, b)) == G.div(x, y);
}

// a^k para cada k de ks (salvo 0^k con k < 0, que lanza).
template <class K>
bool potencias_iguales(const K& F, const alcp::Fp& G, const typename K::Elem& a, const BigInt& x,
                       const std::vector<BigInt>& ks) {
    bool ok = true;
    for (const BigInt& k : ks)
        if (x != 0 || k >= 0) ok = ok && F.to_bigint(F.pow(a, k)) == G.pow(x, k);
    return ok;
}

// from_int de cada entero de ws.
template <class K>
bool from_int_igual(const K& F, const alcp::Fp& G, const std::vector<BigInt>& ws) {
    bool ok = true;
    for (const BigInt& w : ws) ok = ok && F.to_bigint(F.from_int(w)) == G.from_int(w);
    return ok;
}

// from_i64 (conversión directa del binding) = from_int, también en los bordes.
template <class K>
void comprueba_from_i64(const K& F, const alcp::Fp& G, const std::vector<long long>& vs, const std::string& tag) {
    bool oki = true;
    for (long long v : vs) {
        BigInt b;
        const std::uint64_t mag = v >= 0 ? static_cast<std::uint64_t>(v) : 0ULL - static_cast<std::uint64_t>(v);
        mpz_import(b.get_mpz_t(), 1, -1, 8, 0, 0, &mag);
        if (v < 0) b = -b;
        oki = oki && F.from_i64(v) == F.from_int(b) && F.to_bigint(F.from_i64(v)) == G.from_int(b);
    }
    CHECK_MSG(oki, ("from_i64" + tag).c_str());
}

// Constantes, 0^k, cardinal, capacidad FFT y raíz p-ésima.
template <class K>
void comprueba_constantes(const K& F, const alcp::Fp& G, const BigInt& p, const std::string& tag) {
    CHECK(F.to_bigint(F.pow(F.zero(), BigInt(0))) == 1);
    CHECK(F.is_zero(F.pow(F.zero(), BigInt(5))));
    CHECK(F.is_one(F.one()) && F.is_zero(F.zero()) && F.eq(F.one(), F.one()));
    CHECK(F.cardinality() == p && F.characteristic() == p);
    CHECK_MSG(F.fft_capacity() == G.fft_capacity(), ("fft_capacity" + tag).c_str());
    const auto tres = F.from_int(BigInt(3));
    CHECK(F.pth_root(tres) == tres);
}

// ---------------------------------------------------------------------------
// 4. Polinomios
// ---------------------------------------------------------------------------

// Operaciones con dos polinomios aleatorios de grados d y d/2 + 1.
template <class Perfil>
void compara_grado(const alcp::Fp& G, const typename Perfil::Cuerpo& F, typename Perfil::Generador& R,
                   const BigInt& p, int d, const std::string& tag) {
    using namespace alcp;
    using PG = Poly<Fp>;
    using PF = Poly<typename Perfil::Cuerpo>;
    const auto ai = rand_ints(R, p, static_cast<std::size_t>(d) + 1);
    const auto bi = rand_ints(R, p, static_cast<std::size_t>(d / 2) + 2);
    PG a = PG::from_ints(G, ai), b = PG::from_ints(G, bi);
    PF fa = PF::from_ints(F, ai), fb = PF::from_ints(F, bi);
    CHECK_MSG(big(fa) == big(a), ("from_ints" + tag).c_str());
    for (MulAlgo al : {MulAlgo::Auto, MulAlgo::Schoolbook, MulAlgo::Karatsuba, MulAlgo::FFT, MulAlgo::Kronecker})
        CHECK_MSG(big(fa.mul(fb, al)) == big(a.mul(b, al)), ("mul" + tag).c_str());
    CHECK_MSG(big(fa * fa) == big(a * a), ("cuadrado" + tag).c_str());
    CHECK_MSG(big(fa + fb) == big(a + b) && big(fa - fb) == big(a - b) && big(fb - fa) == big(b - a),
              ("suma/resta" + tag).c_str());
    CHECK_MSG(big(-fa) == big(-a), ("opuesto" + tag).c_str());
    if (!b.is_zero()) {
        auto [q, r] = a.divmod(b);
        auto [fq, fr] = fa.divmod(fb);
        auto [nq, nr] = fa.divmod_newton(fb);
        CHECK_MSG(big(fq) == big(q) && big(fr) == big(r) && big(nq) == big(q) && big(nr) == big(r),
                  ("divmod" + tag).c_str());
    }
    CHECK_MSG(big(PF::gcd(fa, fb)) == big(PG::gcd(a, b)), ("gcd" + tag).c_str());
    auto e = PG::gcd_ext(a, b);
    auto fe = PF::gcd_ext(fa, fb);
    CHECK_MSG(big(fe.g) == big(e.g) && big(fe.x) == big(e.x) && big(fe.y) == big(e.y), ("gcd_ext" + tag).c_str());
    CHECK_MSG(big(fa.derivative()) == big(a.derivative()) && big(fa.monic()) == big(a.monic()),
              ("derivative/monic" + tag).c_str());
    const BigInt x0 = R.below(p);
    CHECK_MSG(F.to_bigint(fa.evaluate(F.from_int(x0))) == a.evaluate(G.from_int(x0)), ("evaluate" + tag).c_str());
    if (d <= 33) CHECK_MSG(big(fb.compose(fb)) == big(b.compose(b)), ("compose" + tag).c_str());
    if (b.degree() >= 1 && d <= 140) {
        const BigInt k = p * p + 12345;
        CHECK_MSG(big(PF::pow_mod(fa, k, fb)) == big(PG::pow_mod(a, k, b)), ("pow_mod" + tag).c_str());
        if constexpr (requires { Perfil::tras_pow_mod(G, F, b, fb, k, tag); }) Perfil::tras_pow_mod(G, F, b, fb, k, tag);
        CHECK_MSG(big(fb.pow(BigInt(3))) == big(b.pow(BigInt(3))), ("pow" + tag).c_str());
        const PG g = PG::gcd(a, b);
        if (g.degree() == 0) CHECK_MSG(big(PF::inv_mod(fa, fb)) == big(PG::inv_mod(a, b)), ("inv_mod" + tag).c_str());
    }
    CHECK_MSG(fa.to_string() == a.to_string(), ("to_string" + tag).c_str());
}

// Half-GCD, Kronecker y Newton: grados 1300 y 1100, por encima de los umbrales.
template <class Perfil>
void compara_grados_grandes(const alcp::Fp& G, const typename Perfil::Cuerpo& F, typename Perfil::Generador& R,
                            const BigInt& p, const std::string& tag) {
    using namespace alcp;
    using PG = Poly<Fp>;
    using PF = Poly<typename Perfil::Cuerpo>;
    const auto ai = rand_ints(R, p, 1300), bi = rand_ints(R, p, 1100);
    PG a = PG::from_ints(G, ai), b = PG::from_ints(G, bi);
    PF fa = PF::from_ints(F, ai), fb = PF::from_ints(F, bi);
    auto e = PG::gcd_ext_classic(a, b);
    auto fe = PF::gcd_ext(fa, fb);
    CHECK_MSG(big(fe.g) == big(e.g) && big(fe.x) == big(e.x) && big(fe.y) == big(e.y),
              ("gcd_ext con half-GCD" + tag).c_str());
    const PG c = a * b;
    const PF fc = fa * fb;
    CHECK_MSG(big(fc) == big(c), ("producto de Kronecker 1300x1100" + tag).c_str());
    CHECK_MSG(big(PF::gcd(fc, fa * fa)) == big(PG::gcd(c, a * a)), ("gcd de grado ~2600" + tag).c_str());
    auto [q, r] = (c * c).divmod(a);
    auto [fq, fr] = (fc * fc).divmod(fa);
    CHECK_MSG(big(fq) == big(q) && big(fr) == big(r), ("divmod de Newton" + tag).c_str());
    if constexpr (requires { Perfil::con_grados_grandes(a, c, fa, fb, tag); }) Perfil::con_grados_grandes(a, c, fa, fb, tag);
}

// distinct_degree del radical mónico de f y, si coincide, equal_degree de cada
// parte con la misma semilla.
template <class PG, class PF>
void compara_ddf_y_edf(const PG& f, const PF& ff, unsigned long semilla, const std::string& tag) {
    using namespace alcp;
    const PG rg = f.radical().monic();
    const PF rf = ff.radical().monic();
    const auto dg = rg.distinct_degree();
    const auto df = rf.distinct_degree();
    bool okd = dg.size() == df.size();
    for (std::size_t i = 0; okd && i < dg.size(); ++i) okd = dg[i].first == df[i].first && big(dg[i].second) == big(df[i].second);
    CHECK_MSG(okd, ("distinct_degree" + tag).c_str());
    for (std::size_t i = 0; okd && i < dg.size(); ++i) {
        set_seed(semilla + 5);
        const auto eg = dg[i].second.equal_degree(dg[i].first);
        set_seed(semilla + 5);
        const auto ef = df[i].second.equal_degree(df[i].first);
        bool oke = eg.size() == ef.size();
        for (std::size_t j = 0; oke && j < eg.size(); ++j) oke = big(eg[j]) == big(ef[j]);
        CHECK_MSG(oke, ("equal_degree" + tag).c_str());
    }
}

// Factorización e irreducibilidad de f = c^2·h (c mónico de grado d, h de grado
// 3), con la misma semilla en los dos cuerpos y el mismo consumo del generador.
template <class Perfil>
void compara_factorizacion(const alcp::Fp& G, const typename Perfil::Cuerpo& F, typename Perfil::Generador& R,
                           const BigInt& p, int d, unsigned long semilla, const std::string& tag) {
    using namespace alcp;
    using PG = Poly<Fp>;
    using PF = Poly<typename Perfil::Cuerpo>;
    auto ci = rand_ints(R, p, static_cast<std::size_t>(d) + 1);
    ci.back() = 1;
    PG f = PG::from_ints(G, ci);
    f = f * f * PG::from_ints(G, rand_ints(R, p, 4));
    if (f.is_zero()) return;
    PF ff = PF::from_ints(F, big(f));
    set_seed(semilla + 1);
    auto fac = f.factor();
    set_seed(semilla + 1);
    auto ffac = ff.factor();
    CHECK_MSG(mismos_factores(fac, ffac, F), ("factor (mismo orden canónico)" + tag).c_str());
    CHECK_MSG(ff.is_irreducible() == f.is_irreducible() && ff.is_squarefree() == f.is_squarefree(),
              ("is_irreducible/is_squarefree" + tag).c_str());
    CHECK_MSG(big(ff.radical()) == big(f.radical()), ("radical" + tag).c_str());
    compara_ddf_y_edf(f, ff, semilla, tag);
    for (const auto& [u, m] : fac.factors) {
        const PF fu = PF::from_ints(F, big(u));
        CHECK_MSG(ff.multiplicity(fu) == f.multiplicity(u) && fu.is_irreducible() == u.is_irreducible(),
                  ("multiplicity/is_irreducible de los factores" + tag).c_str());
    }
    // El generador queda en el mismo estado: el siguiente aleatorio coincide.
    set_seed(semilla + 2);
    (void)f.factor();
    const BigInt sig = rand_below(pot2(64));
    set_seed(semilla + 2);
    (void)ff.factor();
    CHECK_MSG(rand_below(pot2(64)) == sig, ("mismo consumo del generador en factor" + tag).c_str());
}

// P::random y K.random con la misma semilla.
template <class K>
void compara_aleatorios(const alcp::Fp& G, const K& F, unsigned long semilla, const std::string& tag) {
    using namespace alcp;
    set_seed(semilla + 3);
    const Poly<Fp> rg = Poly<Fp>::random(G, 50);
    const BigInt rgx = G.random();
    const BigInt sig = rand_below(pot2(64));
    set_seed(semilla + 3);
    const Poly<K> rf = Poly<K>::random(F, 50);
    const BigInt rfx = F.to_bigint(F.random());
    CHECK_MSG(big(rf) == big(rg) && rfx == rgx && rand_below(pot2(64)) == sig, ("P::random y K.random" + tag).c_str());
}

// Sección 4 completa: Poly<Cuerpo> frente a Poly<Fp> con el primo p.
template <class Perfil>
void test_polinomios(const BigInt& p, unsigned long semilla, Tamano tamano) {
    alcp::Fp G(p);
    typename Perfil::Cuerpo F(p);
    typename Perfil::Generador R{semilla};
    const std::string tag = Perfil::etiqueta(p);
    for (int d : Perfil::grados(tamano)) compara_grado<Perfil>(G, F, R, p, d, tag);
    if (tamano == Tamano::grande) compara_grados_grandes<Perfil>(G, F, R, p, tag);
    for (int d : Perfil::grados_factor(tamano)) compara_factorizacion<Perfil>(G, F, R, p, d, semilla, tag);
    compara_aleatorios(G, F, semilla, tag);
}

// ---------------------------------------------------------------------------
// 5. FFT y generador en frío
// ---------------------------------------------------------------------------

// fft::tables de los dos cuerpos para k = 0..kmax.
template <class K>
bool tablas_iguales(const alcp::Fp& G, const K& F, unsigned long kmax) {
    bool ok = true;
    for (unsigned long k = 0; k <= kmax; ++k) {
        const auto& tg = alcp::fft::tables(G, k);
        const auto& tf = alcp::fft::tables(F, k);
        ok = ok && tg.fwd.size() == tf.fwd.size() && G.to_bigint(tg.inv_n) == F.to_bigint(tf.inv_n);
        for (std::size_t i = 0; ok && i < tg.fwd.size(); ++i)
            ok = tg.fwd[i] == F.to_bigint(tf.fwd[i]) && tg.inv[i] == F.to_bigint(tf.inv[i]);
    }
    return ok;
}

// dft / idft (fast.hpp) de 8 puntos con la raíz 8-ésima que sale de raiz.
template <class K, class Rng>
void compara_dft(const alcp::Fp& G, const K& F, Rng& R, const BigInt& p, const BigInt& raiz, const std::string& tag) {
    using namespace alcp;
    const auto ai = rand_ints(R, p, 8);
    std::vector<typename K::Elem> af;
    for (const auto& x : ai) af.push_back(F.from_int(x));
    const BigInt g = G.pow(raiz, pot2(static_cast<unsigned>(G.fft_capacity() - 3)));
    const auto dg = fast::dft(G, g, 3, ai);
    const auto df = fast::dft(F, F.from_int(g), 3, af);
    bool okd = dg.size() == df.size();
    for (std::size_t i = 0; okd && i < dg.size(); ++i) okd = dg[i] == F.to_bigint(df[i]);
    const auto vf = fast::idft(F, F.from_int(g), 3, df);
    for (std::size_t i = 0; okd && i < vf.size(); ++i) okd = F.to_bigint(vf[i]) == ai[i];
    CHECK_MSG(okd, ("fast::dft/idft" + tag).c_str());
}

// 5a. fft_base_root y tablas en cuerpos nuevos con la misma semilla.
template <class K, class Rng>
void compara_raiz_y_tablas(Rng& R, const BigInt& p, unsigned long semilla, const std::string& tag) {
    using namespace alcp;
    set_seed(semilla);
    Fp G(p);
    const BigInt raiz = G.fft_base_root();
    const BigInt sig = rand_below(pot2(64));
    set_seed(semilla);
    K F(p);
    CHECK_MSG(F.to_bigint(F.fft_base_root()) == raiz, ("fft_base_root" + tag).c_str());
    CHECK_MSG(rand_below(pot2(64)) == sig, ("consumo del generador en fft_base_root" + tag).c_str());
    const unsigned long kmax = std::min<unsigned long>(G.fft_capacity(), 8);
    CHECK_MSG(tablas_iguales(G, F, kmax), ("fft::tables" + tag).c_str());
    if (kmax >= 3) compara_dft(G, F, R, p, raiz, tag);
}

// 5b. Producto en frío con la regla Auto: FpN no usa la FFT, pero pide la raíz
// exactamente cuando la pediría Poly<Fp> (L >= 64; con L < 64 o el escolar,
// no).  Devuelve si Fp construyó las tablas.
template <class K, class Rng>
bool compara_producto_en_frio(Rng& R, const BigInt& p, std::size_t na, std::size_t nb, unsigned long semilla,
                              const std::string& tag) {
    using namespace alcp;
    using PG = Poly<Fp>;
    using PF = Poly<K>;
    const auto ai = rand_ints(R, p, na), bi = rand_ints(R, p, nb);
    set_seed(semilla + 10);
    Fp G(p);
    const PG c = PG::from_ints(G, ai).mul(PG::from_ints(G, bi), MulAlgo::Schoolbook);
    const bool vacia_g0 = G.fft_cache_.empty();
    const PG d = PG::from_ints(G, ai) * PG::from_ints(G, bi);
    const bool vacia_g = G.fft_cache_.empty();
    const BigInt sig = rand_below(pot2(64));
    set_seed(semilla + 10);
    K F(p);
    const PF fc = PF::from_ints(F, ai).mul(PF::from_ints(F, bi), MulAlgo::Schoolbook);
    const bool vacia_f0 = F.fft_cache_.empty();
    const PF fd = PF::from_ints(F, ai) * PF::from_ints(F, bi);
    CHECK_MSG(big(fc) == big(c) && big(fd) == big(d), ("producto en frío" + tag).c_str());
    CHECK_MSG(vacia_g0 && vacia_f0 && vacia_g == F.fft_cache_.empty(), ("estado de fft_cache_ en frío" + tag).c_str());
    CHECK_MSG(rand_below(pot2(64)) == sig, ("consumo del generador en mul en frío" + tag).c_str());
    // Con la caché ya llena, mul con FFT explícita (si cabe) da lo mismo.
    CHECK_MSG(big(PF::from_ints(F, ai).mul(PF::from_ints(F, bi), MulAlgo::FFT)) ==
                  big(PG::from_ints(G, ai).mul(PG::from_ints(G, bi), MulAlgo::FFT)),
              ("mul con FFT" + tag).c_str());
    return !vacia_g;
}

// 5c. Rutas «sin generador» en frío: divmod, gcd y gcd_ext no construyen
// tablas que Fp no construya.
template <class K, class Rng>
void compara_division_en_frio(Rng& R, const BigInt& p, std::size_t na, std::size_t nb, unsigned long semilla,
                              const std::string& tag) {
    using namespace alcp;
    using PG = Poly<Fp>;
    using PF = Poly<K>;
    const auto ai = rand_ints(R, p, na), bi = rand_ints(R, p, nb);
    set_seed(semilla + 20);
    Fp G(p);
    const PG a = PG::from_ints(G, ai), b = PG::from_ints(G, bi);
    auto [q, r] = a.divmod(b);
    const PG g = PG::gcd(a, b);
    auto e = PG::gcd_ext(a, b);
    const bool vacia_g = G.fft_cache_.empty();
    const BigInt sig = rand_below(pot2(64));
    set_seed(semilla + 20);
    K F(p);
    const PF fa = PF::from_ints(F, ai), fb = PF::from_ints(F, bi);
    auto [fq, fr] = fa.divmod(fb);
    const PF fg = PF::gcd(fa, fb);
    auto fe = PF::gcd_ext(fa, fb);
    const bool vacia_f = F.fft_cache_.empty();
    CHECK_MSG(big(fq) == big(q) && big(fr) == big(r) && big(fg) == big(g) && big(fe.g) == big(e.g) &&
                  big(fe.x) == big(e.x) && big(fe.y) == big(e.y),
              ("divmod/gcd/gcd_ext en frío" + tag).c_str());
    CHECK_MSG(vacia_g == vacia_f, ("fft_cache_ tras divmod/gcd en frío" + tag).c_str());
    CHECK_MSG(rand_below(pot2(64)) == sig, ("consumo del generador en divmod/gcd en frío" + tag).c_str());
}

// Sección 5 completa (sin pow_mod en frío, que cada test hace a su manera).
template <class Perfil>
void test_fft(const BigInt& p, unsigned long semilla) {
    using K = typename Perfil::Cuerpo;
    const std::string tag = Perfil::etiqueta(p);
    typename Perfil::Generador R{semilla};
    compara_raiz_y_tablas<K>(R, p, semilla, tag);
    int construidas = 0;
    for (auto [na, nb] : Perfil::productos_en_frio())
        construidas += compara_producto_en_frio<K>(R, p, na, nb, semilla, tag) ? 1 : 0;
    if (alcp::Fp(p).fft_capacity() >= 8)
        CHECK_MSG(construidas > 0, ("algún producto en frío construye las tablas" + tag).c_str());
    for (auto [na, nb] : Perfil::divisiones_en_frio()) compara_division_en_frio<K>(R, p, na, nb, semilla, tag);
}

}  // namespace apoyo
