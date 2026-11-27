"""Reproduce the CPython 2.7 behaviours that leak into BETA 1.0.7's output.

BETA 1.0.7 was written for Python 2. Several of its outputs depend on details that changed in
Python 3, so a faithful port has to emulate them explicitly:

* **dict / set iteration order.** Python 2.7 iterates a dict or set in hash-table slot order,
  which depends on each key's hash, the insertion sequence and the table resizes. BETA iterates
  dicts in several places where the order is visible (ties in stable sorts, a motif/index
  mismatch bug in the pairwise motif tests, ...). :func:`py2_order` returns keys in exactly the
  order CPython 2.7 (64-bit, hash randomisation off, which is the 2.7 default) would iterate them.
* **``str(float)``** used 12 significant digits (``'%.12g'``) instead of the shortest repr.
* **integer division** ``a/b`` on ints floors (use ``//`` in callers).

Only the key types BETA uses are supported: ``str``, ``int``, ``float`` and tuples of those.
"""
from __future__ import annotations

import math
from typing import Hashable, Iterable, List, Sequence

_MASK64 = (1 << 64) - 1
_PERTURB_SHIFT = 5
_MINSIZE = 8


def _to_signed(x: int) -> int:
    x &= _MASK64
    return x - (1 << 64) if x >> 63 else x


def _str_hash(s: str) -> int:
    """``string_hash`` from CPython 2.7 Objects/stringobject.c (byte strings, no randomisation)."""
    b = s.encode("latin-1") if isinstance(s, str) else s
    if not b:
        return 0
    x = (b[0] << 7) & _MASK64
    for c in b:
        x = ((1000003 * x) ^ c) & _MASK64
    x ^= len(b)
    x = _to_signed(x)
    return -2 if x == -1 else x


def _int_hash(i: int) -> int:
    """``int_hash``/``long_hash`` for values that fit in a C long (all BETA ever hashes)."""
    if -(1 << 63) <= i < (1 << 63):
        return -2 if i == -1 else i
    raise ValueError("py2 hash of ints outside the C long range is not implemented")


def _float_hash(v: float) -> int:
    """``_Py_HashDouble`` from CPython 2.7 Objects/object.c."""
    if math.isinf(v):
        return 314159 if v > 0 else -271828
    if math.isnan(v):
        return 0
    fractpart, intpart = math.modf(v)
    if fractpart == 0.0:
        if abs(intpart) < 2.0 ** 63:
            return _int_hash(int(intpart))
        raise ValueError("py2 hash of huge integral floats is not implemented")
    m, expo = math.frexp(v)
    m *= 2147483648.0  # 2**31
    hipart = int(m)  # C cast truncates toward zero
    m = (m - hipart) * 2147483648.0
    x = _to_signed(hipart + int(m) + (expo << 15))
    return -2 if x == -1 else x


def _tuple_hash(t: tuple) -> int:
    """``tuplehash`` from CPython 2.7 Objects/tupleobject.c."""
    x = 0x345678
    mult = 1000003
    n = len(t)
    for item in t:
        n -= 1
        y = py2_hash(item)
        x = _to_signed((x ^ y) * mult)
        mult = _to_signed(mult + 82520 + n + n)
    x = _to_signed(x + 97531)
    return -2 if x == -1 else x


def py2_hash(obj: Hashable) -> int:
    """Return ``hash(obj)`` as CPython 2.7 on a 64-bit platform would compute it."""
    if isinstance(obj, bool):
        return int(obj)
    if isinstance(obj, (str, bytes)):
        return _str_hash(obj)
    if isinstance(obj, int):
        return _int_hash(obj)
    if isinstance(obj, float):
        return _float_hash(obj)
    if isinstance(obj, tuple):
        return _tuple_hash(obj)
    raise TypeError("py2_hash: unsupported type %r" % type(obj))


class _Table:
    """Open-addressing table with CPython 2.7's probe sequence and resize policy.

    dict (``PyDict_SetItem``/``dictresize``) and set (``set_add_key``/``set_table_resize``) use the
    same probing (``i = 5*i + perturb + 1``), the same 2/3 fill trigger and the same growth rule
    (x4, or x2 above 50000 used entries), so one implementation serves both. Deletions are not
    modelled; callers that delete keys only do so after all insertions, which leaves the
    iteration order of the remaining keys unchanged.
    """

    __slots__ = ("mask", "slots", "used", "index")

    def __init__(self) -> None:
        self.mask = _MINSIZE - 1
        self.slots: List[object] = [None] * _MINSIZE
        self.used = 0
        self.index: dict = {}

    def _insert_clean(self, key: object, h: int) -> None:
        """``insertdict_clean`` / ``set_insert_clean``: probe until an empty slot is found."""
        mask = self.mask
        slots = self.slots
        perturb = h & _MASK64  # the C code works on the hash as an unsigned size_t
        i = perturb & mask
        while slots[i & mask] is not None:
            i = (i * 5 + perturb + 1) & _MASK64
            perturb >>= _PERTURB_SHIFT
        slots[i & mask] = (key, h)

    def add(self, key: Hashable) -> None:
        if key in self.index:
            return
        h = py2_hash(key)
        self._insert_clean(key, h)
        self.index[key] = None
        self.used += 1
        # fill == used because nothing is ever deleted
        if self.used * 3 >= (self.mask + 1) * 2:
            self._resize(self.used * 2 if self.used > 50000 else self.used * 4)

    def _resize(self, minused: int) -> None:
        newsize = _MINSIZE
        while newsize <= minused:
            newsize <<= 1
        old = self.slots
        self.mask = newsize - 1
        self.slots = [None] * newsize
        for entry in old:
            if entry is not None:
                self._insert_clean(entry[0], entry[1])

    def keys(self) -> list:
        return [e[0] for e in self.slots if e is not None]


def py2_order(keys: Iterable[Hashable]) -> list:
    """Keys (deduplicated) in the order a py2.7 dict/set built by inserting them would iterate."""
    t = _Table()
    for k in keys:
        t.add(k)
    return t.keys()


def py2_str_float(v: float) -> str:
    """``str(float)`` under Python 2.7: 12 significant digits, '.0' appended to integral values."""
    s = "%.12g" % v
    if s.isdigit() or (s[0] == "-" and s[1:].isdigit()):
        s += ".0"
    return s

