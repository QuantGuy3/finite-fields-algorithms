"""Analizador de expresiones (descendente recursivo) para elementos y polinomios.

Gramática (de menor a mayor precedencia)::

    suma     := termino (('+' | '-') termino)*
    termino  := unario (('*' | '/') unario | implicito)*
    implicito:= potencia            (si empieza por una variable o por '(')
    unario   := ('+' | '-') unario | potencia
    potencia := atomo [('^' | '**') exponente | superindice]
    exponente:= ['+' | '-'] ENTERO | '(' ['+' | '-'] ENTERO ')'
    atomo    := ENTERO | VARIABLE | '(' suma ')'

Admite multiplicación implícita (``2x``, ``3a^2x``, ``(a+1)(x-1)``, ``2 x``),
superíndices Unicode (``x²``, ``x¹⁰``, ``a⁻¹``), ``·``, ``⋅``, ``×`` y ``∗``
como producto, ``÷`` como división, ``−`` (menos Unicode) y espacios.  Un
número no se multiplica implícitamente por otro número (``2 3`` es un error).

Las variables son secuencias de letras; una secuencia se reparte entre los
nombres conocidos tomando en cada paso el más largo que encaja (con
``a`` y ``x``, ``ax`` es ``a·x``).

La expresión se evalúa en la estructura destino con sus propias operaciones:
el llamante da la función que convierte un entero literal, el diccionario de
variables y, opcionalmente, la división.  Los errores de sintaxis son
``ValueError`` con la cadena y un ``^`` bajo la posición del fallo; los errores
de cálculo (división por cero, potencias no válidas) conservan su tipo
(``ZeroDivisionError``, ``ValueError``) y también señalan la posición.
"""
from __future__ import annotations

import operator
from typing import Callable, Dict, List, Mapping, NamedTuple, Optional, Set

# Profundidad máxima de paréntesis (evita RecursionError con entradas hostiles).
PROFUNDIDAD_MAXIMA = 100

_SUPER = {"⁰": "0", "¹": "1", "²": "2", "³": "3", "⁴": "4", "⁵": "5",
          "⁶": "6", "⁷": "7", "⁸": "8", "⁹": "9", "⁻": "-", "⁺": "+"}
_OPERADORES = {"+": "+", "-": "-", "−": "-", "*": "*", "·": "*", "⋅": "*",
               "×": "*", "∗": "*", "/": "/", "÷": "/", "^": "^"}
_DIGITOS = frozenset("0123456789")

# Tipos de token
NUM, VAR, OP, ABRE, CIERRA, SUP, FIN = "número", "variable", "operador", "(", ")", "superíndice", "fin"


class Token(NamedTuple):
    tipo: str
    valor: object
    pos: int


def mensaje(texto: str, pos: int, motivo: str) -> str:
    """``motivo`` seguido de la expresión y un ``^`` bajo la posición ``pos``."""
    # Tabuladores y saltos de línea se muestran como espacios (para alinear el ^).
    linea = "".join(" " if c in "\t\r\n\v\f" else c for c in texto)
    return f"{motivo}\n    {linea}\n    {' ' * pos}^"


def _error(texto: str, pos: int, motivo: str) -> ValueError:
    return ValueError(mensaje(texto, pos, motivo))


#: Longitud de los bloques de cifras que se convierten con int(): por debajo del
#: mínimo configurable del límite de CPython (sys.set_int_max_str_digits, >= 640).
BLOQUE_CIFRAS = 600


def _cifras_a_entero(cifras: str) -> int:
    """Entero de una cadena de cifras ASCII de cualquier longitud (divide y vencerás)."""
    if len(cifras) <= BLOQUE_CIFRAS:
        return int(cifras)
    mitad = len(cifras) // 2
    return (_cifras_a_entero(cifras[:mitad]) * 10 ** (len(cifras) - mitad)
            + _cifras_a_entero(cifras[mitad:]))


def entero_decimal(texto: str) -> int:
    """``int(texto)`` para un entero decimal ASCII con signo opcional, sin el límite
    de cifras de CPython (4300 por defecto): el resto de la librería admite enteros
    de cualquier tamaño.  ``ValueError`` si ``texto`` no es un entero."""
    signo = -1 if texto[:1] == "-" else 1
    cifras = texto[1:] if texto[:1] in ("+", "-") else texto
    if not (cifras.isascii() and cifras.isdigit()):
        raise ValueError(f"no es un entero decimal: {texto!r}")
    return signo * _cifras_a_entero(cifras)


def letras(texto: str) -> Set[str]:
    """Conjunto de letras (caracteres alfabéticos) que aparecen en ``texto``."""
    return {c for c in texto if c.isalpha()}


def _fin_de_racha(texto: str, i: int, pertenece: Callable[[str], bool]) -> int:
    """Primera posición desde ``i`` cuyo carácter no cumple ``pertenece``."""
    j, n = i, len(texto)
    while j < n and pertenece(texto[j]):
        j += 1
    return j


class _Lexico:
    """Analizador léxico: cada lector consume un token desde ``i`` y devuelve
    la posición siguiente."""

    def __init__(self, texto: str, nombres: Mapping[str, object]):
        self.texto = texto
        self.nombres = nombres
        # Nombres ordenados del más largo al más corto (coincidencia más larga).
        self.candidatos = sorted(nombres, key=len, reverse=True)
        self.toks: List[Token] = []

    def tokens(self) -> List[Token]:
        i, n = 0, len(self.texto)
        while i < n:
            i = self._lector(self.texto[i])(i)
        self.toks.append(Token(FIN, None, n))
        return self.toks

    def _lector(self, c: str) -> Callable[[int], int]:
        """Lector que corresponde al carácter ``c``."""
        if c.isspace():
            return self._espacio
        if c in _DIGITOS:
            return self._numero
        if c in _SUPER:
            return self._superindice
        if c.isalpha():
            return self._letras
        if c in _OPERADORES:
            return self._operador
        if c in "()":
            return self._parentesis
        return self._inesperado

    def _espacio(self, i: int) -> int:
        return i + 1

    def _numero(self, i: int) -> int:
        j = _fin_de_racha(self.texto, i, _DIGITOS.__contains__)
        self.toks.append(Token(NUM, entero_decimal(self.texto[i:j]), i))
        return j

    def _superindice(self, i: int) -> int:
        texto = self.texto
        j = _fin_de_racha(texto, i, _SUPER.__contains__)
        cifras = "".join(_SUPER[ch] for ch in texto[i:j])
        try:
            valor = entero_decimal(cifras)
        except ValueError:
            raise _error(texto, i, f"superíndice no válido: {texto[i:j]!r}") from None
        self.toks.append(Token(SUP, valor, i))
        return j

    def _letras(self, i: int) -> int:
        """Reparte la secuencia de letras entre los nombres conocidos."""
        j = _fin_de_racha(self.texto, i, str.isalpha)
        k = i
        while k < j:
            k += len(self._variable(k, j))
        return j

    def _variable(self, k: int, j: int) -> str:
        """Añade el nombre más largo que empieza en ``k`` sin pasar de ``j``."""
        for nombre in self.candidatos:
            if self.texto.startswith(nombre, k) and k + len(nombre) <= j:
                self.toks.append(Token(VAR, nombre, k))
                return nombre
        conocidas = ", ".join(sorted(self.nombres)) or "ninguna"
        raise _error(self.texto, k, f"variable desconocida {self.texto[k:j]!r} "
                                    f"(variables válidas: {conocidas})")

    def _operador(self, i: int) -> int:
        if self.texto.startswith("**", i):
            self.toks.append(Token(OP, "^", i))
            return i + 2
        self.toks.append(Token(OP, _OPERADORES[self.texto[i]], i))
        return i + 1

    def _parentesis(self, i: int) -> int:
        c = self.texto[i]
        self.toks.append(Token(ABRE if c == "(" else CIERRA, c, i))
        return i + 1

    def _inesperado(self, i: int) -> int:
        c = self.texto[i]
        pista = " (los números decimales no están admitidos: usa fracciones como 1/2)" \
            if c in ".," else ""
        raise _error(self.texto, i, f"carácter inesperado {c!r}{pista}")


def tokenizar(texto: str, nombres: Mapping[str, object]) -> List[Token]:
    """Divide ``texto`` en tokens; las variables deben estar en ``nombres``."""
    return _Lexico(texto, nombres).tokens()


class _Analizador:
    def __init__(self, texto: str, constante: Callable[[int], object],
                 variables: Mapping[str, object],
                 dividir: Callable[[object, object], object],
                 usadas: Optional[Set[str]],
                 potencias: Optional[Mapping[str, Callable[[object, int], object]]] = None):
        self.texto = texto
        self.potencias = potencias
        self.constante = constante
        self.variables = variables
        self.dividir = dividir
        self.usadas = usadas
        self.toks = tokenizar(texto, variables)
        self.i = 0
        self.profundidad = 0

    # -- utilidades --------------------------------------------------------
    @property
    def actual(self) -> Token:
        return self.toks[self.i]

    def avanzar(self) -> Token:
        t = self.toks[self.i]
        self.i += 1
        return t

    def es_op(self, *ops: str) -> bool:
        t = self.actual
        return t.tipo == OP and t.valor in ops

    def error(self, motivo: str, pos: Optional[int] = None) -> ValueError:
        return _error(self.texto, self.actual.pos if pos is None else pos, motivo)

    def calcular(self, funcion, a, b, pos: int):
        """Aplica una operación que puede fallar; el error señala ``pos``."""
        try:
            return funcion(a, b)
        except (ValueError, ZeroDivisionError) as exc:
            raise type(exc)(mensaje(self.texto, pos, str(exc))) from None

    # -- gramática -----------------------------------------------------------
    def analizar(self):
        if self.actual.tipo == FIN:
            raise self.error("expresión vacía")
        v = self.suma()
        t = self.actual
        if t.tipo != FIN:
            if t.tipo == CIERRA:
                raise self.error("paréntesis ')' sin abrir")
            raise self.error(f"falta un operador antes de {str(t.valor)!r}"
                             if t.tipo == NUM else "símbolo inesperado")
        return v

    def suma(self):
        v = self.termino()
        while self.es_op("+", "-"):
            signo = self.avanzar().valor
            w = self.termino()
            v = v + w if signo == "+" else v - w
        return v

    def termino(self):
        v = self.unario()
        while True:
            t = self.actual
            if t.tipo == OP and t.valor == "*":
                self.avanzar()
                v = v * self.unario()
            elif t.tipo == OP and t.valor == "/":
                self.avanzar()
                v = self.calcular(self.dividir, v, self.unario(), t.pos)
            elif t.tipo in (VAR, ABRE):
                v = v * self.potencia()          # multiplicación implícita
            else:
                return v

    def unario(self):
        # Iterativo (no recursivo): admite cadenas largas de signos.
        negativo = False
        while self.es_op("+", "-"):
            negativo ^= self.avanzar().valor == "-"
        v = self.potencia()
        return -v if negativo else v

    def potencia(self):
        t0 = self.actual
        base = self.atomo()
        t = self.actual
        if t.tipo == OP and t.valor == "^":
            self.avanzar()
            k = self.exponente()
        elif t.tipo == SUP:
            self.avanzar()
            k = t.valor
        else:
            return base
        elevar = operator.pow
        if t0.tipo == VAR and self.potencias is not None:
            # Potencia de una variable con una construcción directa del destino
            # (p. ej. el monomio x^k), equivalente a base ** k.
            elevar = self.potencias.get(t0.valor, operator.pow)
        return self.calcular(elevar, base, k, t.pos)

    def exponente(self) -> int:
        parentesis = self.actual.tipo == ABRE
        if parentesis:
            self.avanzar()
        signo = 1
        if self.es_op("+", "-"):
            signo = -1 if self.avanzar().valor == "-" else 1
        if self.actual.tipo != NUM:
            raise self.error("el exponente debe ser un número entero")
        k = signo * self.avanzar().valor
        if parentesis:
            self.cerrar()
        return k

    def cerrar(self) -> None:
        if self.actual.tipo != CIERRA:
            raise self.error("falta ')'")
        self.avanzar()

    def atomo(self):
        t = self.actual
        if t.tipo == NUM:
            self.avanzar()
            return self.constante(t.valor)
        if t.tipo == VAR:
            self.avanzar()
            if self.usadas is not None:
                self.usadas.add(t.valor)
            return self.variables[t.valor]
        if t.tipo == ABRE:
            self.profundidad += 1
            if self.profundidad > PROFUNDIDAD_MAXIMA:
                raise self.error("expresión demasiado anidada")
            self.avanzar()
            v = self.suma()
            self.cerrar()
            self.profundidad -= 1
            return v
        raise self.error("se esperaba un número, una variable o '('")


#: Las cadenas de hasta esta longitud se recuerdan ya analizadas (por destino).
CACHE_LONGITUD_MAXIMA = 1000
#: Número máximo de cadenas recordadas en cada caché (se descarta la más antigua).
CACHE_ENTRADAS = 512


class Cache:
    """Caché pequeña de resultados del analizador: (destino, texto) -> valor.

    Solo guarda cadenas ``str`` exactas (no subclases) de hasta
    :data:`CACHE_LONGITUD_MAXIMA` caracteres y los análisis que terminaron
    bien (los errores se recalculan, con el mismo mensaje).  El destino (un
    cuerpo o un anillo, que viven tanto como el proceso porque están
    cacheados) se identifica por su ``id`` y se comprueba al leer.
    """

    __slots__ = ("_d",)

    def __init__(self) -> None:
        self._d: dict = {}

    def get(self, destino, texto):
        if type(texto) is not str:
            return None
        r = self._d.get((id(destino), texto))
        return r[1] if r is not None and r[0] is destino else None

    def put(self, destino, texto, valor) -> None:
        if type(texto) is not str or len(texto) > CACHE_LONGITUD_MAXIMA:
            return
        d = self._d
        if len(d) >= CACHE_ENTRADAS:
            del d[next(iter(d))]
        d[(id(destino), texto)] = (destino, valor)


def analizar(texto: str, constante: Callable[[int], object],
             variables: Optional[Mapping[str, object]] = None,
             dividir: Callable[[object, object], object] = operator.truediv,
             usadas: Optional[Set[str]] = None,
             potencias: Optional[Mapping[str, Callable[[object, int], object]]] = None):
    """Evalúa ``texto`` con las operaciones de los valores de la estructura destino.

    ``constante(n)`` convierte un entero literal ``n >= 0``; ``variables``
    asocia cada nombre a su valor; ``dividir(a, b)`` implementa ``/``.  Si se da
    ``usadas``, se le añaden los nombres de variable que aparecen.
    ``potencias`` asocia (opcionalmente) a un nombre de variable una función
    ``elevar(valor, k)`` equivalente a ``valor ** k`` pero más barata.
    """
    vars_: Dict[str, object] = dict(variables or {})
    return _Analizador(texto, constante, vars_, dividir, usadas, potencias).analizar()
