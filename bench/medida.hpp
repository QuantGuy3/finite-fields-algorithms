// medida.hpp — Bucles de medida comunes de los medidores (bench/calibra_*.cpp).
//
// Cada medidor tenía su copia de los mismos dos bucles, con otras constantes.
// Aquí están una sola vez, con las constantes como parámetros:
//
//   * medida::por_llamada<Unidad>(fn, pauta): repite fn(i) (i = veces % ciclo,
//     para alternar entre varias entradas) hasta que la tanda dura `minimo`
//     unidades, y devuelve el mejor tiempo medio de `tandas` tandas;
//   * medida::con_repeticiones(f, minimo): dobla las repeticiones de f() hasta
//     que una pasada dura `minimo` segundos y devuelve los ns por llamada.
#pragma once

#include <algorithm>
#include <chrono>
#include <climits>
#include <cstddef>

namespace medida {

using reloj = std::chrono::steady_clock;

struct Pauta {
    int tandas = 1;           // se devuelve el mejor tiempo medio de las tandas
    double minimo = 0;        // duración mínima de una tanda, en la unidad de la medida
    int ciclo = 1;            // fn recibe veces % ciclo
    int min_veces = 1;        // llamadas mínimas por tanda
    int max_veces = INT_MAX;  // llamadas máximas por tanda (aunque no llegue al mínimo)
};

// Tiempo medio por llamada en la unidad Unidad (std::micro, std::milli, std::nano).
template <class Unidad, class Fn>
double por_llamada(Fn&& fn, const Pauta& p) {
    double mejor = 1e300;
    for (int tanda = 0; tanda < p.tandas; ++tanda) {
        int veces = 0;
        const auto t0 = reloj::now();
        double dt = 0;
        do {
            fn(veces % p.ciclo);
            ++veces;
            dt = std::chrono::duration<double, Unidad>(reloj::now() - t0).count();
        } while ((dt < p.minimo && veces < p.max_veces) || veces < p.min_veces);
        mejor = std::min(mejor, dt / veces);
    }
    return mejor;
}

// Nanosegundos por llamada de f(): repite f hasta pasar de `minimo` segundos.
template <class Fn>
double con_repeticiones(Fn&& f, double minimo) {
    std::size_t reps = 1;
    while (true) {
        const auto t0 = reloj::now();
        for (std::size_t i = 0; i < reps; ++i) f();
        const double s = std::chrono::duration<double>(reloj::now() - t0).count();
        if (s >= minimo) return s * 1e9 / static_cast<double>(reps);
        reps = s <= 0 ? reps * 16
                      : std::max<std::size_t>(reps * 2, static_cast<std::size_t>(static_cast<double>(reps) * minimo * 1.2 / s));
    }
}

}  // namespace medida
