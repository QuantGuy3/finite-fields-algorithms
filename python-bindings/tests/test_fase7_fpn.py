"""Fase 7, propuesta 3: backend de dos palabras (FpN2, ``backend == 'u128'``).

``Fp(p)`` con ``2^62 <= p < 2^128`` usa FpN2 (alcp/fpn.hpp).  Desde Python debe
ser indistinguible del backend GMP (``backend="gmp"``) salvo en la propiedad
``backend``: mismos valores, mensajes, repr, igualdad entre cuerpos y mezclas,
y el mismo consumo del generador aleatorio con la misma semilla.
"""
import pytest

from alcp import alcp_native as al
from paridad_gmp import (Indice, elementos_y_conversiones, factor_y_generador, generador_en_frio_con_fft,
                         igualdad_hash_repr_y_mezclas, misma_bateria, no_primo_mismo_mensaje)

pytestmark = pytest.mark.nativo

M127 = 2**127 - 1
P63 = 2**62 + 135             # el menor primo de 63 bits (primero de FpN2)
P64 = 2**64 - 59              # el mayor primo de 64 bits
P65 = 2**64 + 13
P_NTT128 = 81 * 2**121 + 1    # 128 bits con capacidad FFT 121
P_NTT64 = 2**64 - 2**32 + 1   # 64 bits con capacidad FFT 32
P_MAX = 2**128 - 159          # el mayor primo de 128 bits
PRIMOS = [P63, P64, P65, M127, P_NTT128, P_NTT64, P_MAX]


@pytest.mark.parametrize("p", PRIMOS)
def test_rango_y_backend(p):
    assert al.is_prime(p)
    assert al.Fp(p).backend == "u128" and al.Fp(p, backend="gmp").backend == "gmp"
    assert al.Fp(2**62 - 57).backend == "u64" and al.Fp(2**128 + 51).backend == "u192"  # fase 11: FpN<3>
    assert al.Fq(p, [1, 1]).backend == "u128"  # fase 14: Fq sobre FpN2


@pytest.mark.parametrize("p", PRIMOS)
def test_misma_bateria_que_gmp(p):
    misma_bateria(p)


@pytest.mark.parametrize("p", PRIMOS)
def test_elementos_y_conversiones(p):
    valores = [0, 1, -1, 2, -2, p - 1, p, p + 1, -p, -p - 1, 2**62, 2**63 - 1, -2**63, 2**63, 2**64 - 1, 2**64,
               -2**64, 2**127, 2**128 - 1, 2**128, -(2**200) + 3, 3**300, True, Indice(-7), Indice(2**130)]
    elementos_y_conversiones(p, valores, (3, p - 2, -5, 2**100 + 1), [5, -3, 2**64 + 7, p - 1, -(2**90), 0, 1])


def test_no_primo_mismo_mensaje():
    no_primo_mismo_mensaje(2**100 + 1)


def test_igualdad_hash_repr_y_mezclas():
    igualdad_hash_repr_y_mezclas(M127, P_MAX, 2**128 + 51)
    with pytest.raises(TypeError):
        al.PolyFp(al.Fq(49), [1])


@pytest.mark.parametrize("p", [M127, P_NTT128, P63])
def test_factor_y_generador(p):
    """factor, distinct_degree, equal_degree y random_poly con la misma semilla."""
    factor_y_generador(p)


def test_generador_en_frio_con_fft():
    generador_en_frio_con_fft(P_NTT128, ((20, 20), (40, 40), (5, 200), (20, 200), (100, 100)))
