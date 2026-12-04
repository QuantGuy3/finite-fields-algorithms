// test_fase15_vec_corto.cpp — Fase 15: el contenedor VecCorto.
//
// VecCorto<T, C> guarda hasta C elementos dentro del objeto y el resto en el
// montón.  Se compara con std::vector como modelo: construcción, copia y
// movimiento en las cuatro combinaciones (en línea / montón), push_back,
// resize, assign, swap, comparación y orden; y una secuencia larga de
// operaciones al azar comparando con el modelo tras cada una.
#include "alcp/vec_corto.hpp"
#include "check.hpp"

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

using namespace alcp;

namespace {

// Generador propio (independiente del de la librería).
struct Rng {
    std::uint64_t s;
    std::uint64_t next() {
        std::uint64_t z = (s += 0x9E3779B97F4A7C15ULL);
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
        return z ^ (z >> 31);
    }
    std::size_t hasta(std::size_t n) { return static_cast<std::size_t>(next() % n); }
};

// ---------------------------------------------------------------- 1. VecCorto
// Elemento de tres palabras (como los de FpN<3>): sin operator<.
struct Tres {
    std::uint64_t w[3];
    friend bool operator==(const Tres& a, const Tres& b) { return a.w[0] == b.w[0] && a.w[1] == b.w[1] && a.w[2] == b.w[2]; }
};

template <class T>
T valor(std::uint64_t x) {
    if constexpr (std::is_same_v<T, Tres>) return Tres{{x, x * 3 + 1, ~x}};
    else return static_cast<T>(x);
}

template <class T, std::size_t C>
bool igual(const VecCorto<T, C>& v, const std::vector<T>& m) {
    if (v.size() != m.size() || v.empty() != m.empty()) return false;
    for (std::size_t i = 0; i < m.size(); ++i)
        if (!(v[i] == m[i]) || !(v.data()[i] == m[i])) return false;
    std::size_t k = 0;
    for (const T& x : v)
        if (!(x == m[k++])) return false;
    if (k != m.size()) return false;
    // El invariante de la representación: en línea si y solo si la capacidad es C.
    return v.en_linea() == (v.capacity() == C) && v.capacity() >= C && v.capacity() >= v.size();
}

template <class T, std::size_t C>
void test_vec_corto(const char* nombre) {
    using V = VecCorto<T, C>;
    using M = std::vector<T>;
    const std::string tag = std::string(" (") + nombre + ")";
    auto modelo = [](std::size_t n, std::uint64_t semilla) {
        M m;
        for (std::size_t i = 0; i < n; ++i) m.push_back(valor<T>(semilla * 1000 + i + 1));
        return m;
    };
    CHECK(V::kEnLinea == C);
    {
        V v;
        CHECK_MSG(v.empty() && v.size() == 0 && v.en_linea() && v.begin() == v.end(), ("vacío" + tag).c_str());
    }
    // Construcciones con tamaños a los dos lados de la capacidad.
    bool ok = true;
    for (std::size_t n = 0; n <= 2 * C + 3; ++n) {
        const M m = modelo(n, n);
        const V a(m.begin(), m.end());
        const V b(m);  // desde std::vector
        const V c(n);  // ceros
        const V d(n, valor<T>(7));
        ok = ok && igual(a, m) && igual(b, m) && igual(c, M(n)) && igual(d, M(n, valor<T>(7)));
        ok = ok && a.en_linea() == (n <= C) && c.en_linea() == (n <= C) && d.en_linea() == (n <= C);
        ok = ok && a == b && !(a != b) && a.vector() == m && static_cast<M>(a) == m;
        V e(n, detail::sin_iniciar);  // sin valor: se escribe entero
        for (std::size_t i = 0; i < n; ++i) e[i] = m[i];
        ok = ok && igual(e, m);
    }
    CHECK_MSG(ok, ("construcción" + tag).c_str());
    {
        const V l{valor<T>(1), valor<T>(2)};
        CHECK_MSG(l.size() == 2 && l[0] == valor<T>(1) && l.back() == valor<T>(2) && l.front() == valor<T>(1), ("lista" + tag).c_str());
    }
    // Copia y movimiento, construcción y asignación, en las cuatro combinaciones.
    ok = true;
    for (std::size_t na : {std::size_t(0), std::size_t(1), C, C + 1, 2 * C + 5})
        for (std::size_t nb : {std::size_t(0), std::size_t(1), C, C + 1, 2 * C + 5}) {
            const M ma = modelo(na, 1), mb = modelo(nb, 2);
            const V a(ma), b(mb);
            V c(a);
            ok = ok && igual(c, ma) && igual(a, ma);
            c = b;  // asignación por copia sobre algo que ya tenía valor
            ok = ok && igual(c, mb) && igual(b, mb);
            V d(ma);
            V e(std::move(d));
            ok = ok && igual(e, ma) && d.empty() && d.en_linea();
            V f(mb);
            V g(ma);
            g = std::move(f);
            ok = ok && igual(g, mb) && f.empty() && f.en_linea();
            f = ma;  // el origen de un movimiento se puede volver a usar
            ok = ok && igual(f, ma);
            V h(ma), i(mb);
            h.swap(i);
            ok = ok && igual(h, mb) && igual(i, ma);
            std::swap(h, i);
            ok = ok && igual(h, ma) && igual(i, mb);
            V& ref = h;
            h = ref;  // autoasignación
            ok = ok && igual(h, ma);
            // Un vector que pasó por el montón y se acorta sigue valiendo al copiarlo.
            V j(mb);
            j.resize(std::min<std::size_t>(nb, 1));
            const V k(j);
            ok = ok && k.size() == j.size() && k == j && k.en_linea();
        }
    CHECK_MSG(ok, ("copia, movimiento y swap" + tag).c_str());
    // push_back cruzando la capacidad (también de un elemento propio), resize y assign.
    ok = true;
    {
        V v;
        M m;
        for (std::size_t i = 0; i < 3 * C + 2; ++i) {
            if (i % 3 == 2) {
                v.push_back(v[i / 2]);  // elemento del propio vector
                m.push_back(M(m)[i / 2]);
            } else {
                v.push_back(valor<T>(i));
                m.push_back(valor<T>(i));
            }
            ok = ok && igual(v, m);
        }
        while (!m.empty()) {
            v.pop_back();
            m.pop_back();
            ok = ok && igual(v, m);
        }
        for (std::size_t n : {std::size_t(1), C, C + 1, std::size_t(2), 3 * C, std::size_t(0), C + 2}) {
            v.resize(n, valor<T>(n + 40));
            m.resize(n, valor<T>(n + 40));
            ok = ok && igual(v, m);
            v.resize(n + 1);
            m.resize(n + 1);
            ok = ok && igual(v, m);
        }
        v.assign(C + 4, valor<T>(9));
        m.assign(C + 4, valor<T>(9));
        ok = ok && igual(v, m);
        v.assign(2, v[1]);
        m.assign(2, M(m)[1]);
        ok = ok && igual(v, m);
        v.reserve(4 * C);
        ok = ok && igual(v, m) && v.capacity() >= 4 * C;
        v.clear();
        ok = ok && v.empty();
    }
    CHECK_MSG(ok, ("push_back, resize, assign y reserve" + tag).c_str());
    // Secuencia al azar contra el modelo (dos vectores, para copiar y mover entre ellos).
    ok = true;
    {
        Rng R{12345 + C};
        V v[2];
        M m[2];
        for (int paso = 0; paso < 6000 && ok; ++paso) {
            const std::size_t i = R.hasta(2), j = 1 - i;
            switch (R.hasta(11)) {
                case 0:
                case 1:
                    v[i].push_back(valor<T>(R.next()));
                    m[i].push_back(v[i].back());
                    break;
                case 2:
                    if (!m[i].empty()) v[i].pop_back(), m[i].pop_back();
                    break;
                case 3: {
                    const std::size_t n = R.hasta(2 * C + 3);
                    const T x = valor<T>(R.next());
                    v[i].resize(n, x), m[i].resize(n, x);
                    break;
                }
                case 4:
                    v[i] = v[j], m[i] = m[j];
                    break;
                case 5:
                    v[i] = std::move(v[j]), m[i] = std::move(m[j]);
                    m[j].clear();
                    break;
                case 6:
                    v[i].swap(v[j]), m[i].swap(m[j]);
                    break;
                case 7: {
                    V c(v[i]);
                    V d(std::move(c));
                    v[j] = d, m[j] = m[i];
                    break;
                }
                case 8:
                    if (!m[i].empty()) {
                        const std::size_t k = R.hasta(m[i].size());
                        const T x = valor<T>(R.next());
                        v[i][k] = x, m[i][k] = x;
                    }
                    break;
                case 9: {
                    const std::size_t n = R.hasta(2 * C + 3);
                    const T x = valor<T>(R.next());
                    v[i].assign(n, x), m[i].assign(n, x);
                    break;
                }
                default:
                    if (R.hasta(8) == 0) v[i].clear(), m[i].clear();
                    else v[i].reserve(R.hasta(3 * C)), m[i].reserve(1);
                    break;
            }
            ok = igual(v[0], m[0]) && igual(v[1], m[1]) && (v[0] == v[1]) == (m[0] == m[1]);
        }
    }
    CHECK_MSG(ok, ("secuencia al azar contra std::vector" + tag).c_str());
}

// El orden de VecCorto es el lexicográfico de std::vector.
void test_orden() {
    Rng R{77};
    bool ok = true;
    for (int it = 0; it < 4000 && ok; ++it) {
        std::vector<std::uint64_t> a(R.hasta(7)), b(R.hasta(7));
        for (auto& x : a) x = R.hasta(3);
        for (auto& x : b) x = R.hasta(3);
        const VecCorto<std::uint64_t, 4> va(a), vb(b);
        ok = (va < vb) == (a < b) && (vb < va) == (b < a) && (va == vb) == (a == b) && !(va < va);
    }
    CHECK_MSG(ok, "operator< de VecCorto = el de std::vector");
}

}  // namespace

int main() {
    test_vec_corto<std::uint64_t, 1>("palabras, C = 1");
    test_vec_corto<std::uint64_t, 2>("palabras, C = 2");
    test_vec_corto<std::uint64_t, 8>("palabras, C = 8");
    test_vec_corto<std::uint32_t, 3>("medias palabras, C = 3");
    test_vec_corto<Tres, 2>("tres palabras, C = 2");
    test_vec_corto<Tres, 5>("tres palabras, C = 5");
    test_orden();
    return check::summary("test_fase15_vec_corto");
}
