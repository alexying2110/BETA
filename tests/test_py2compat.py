"""py2 hash / dict / set order emulation vs. real CPython 2.7 (fixture from gen_py2_order_fixture.py)."""
import gzip
import json
import os

from beta.py2compat import py2_hash, py2_order, py2_str_float

HERE = os.path.dirname(__file__)


def _dec(k):
    return tuple(k) if isinstance(k, list) else k


def test_against_python27():
    with gzip.open(os.path.join(HERE, 'data', 'py2_order.jsonl.gz'), 'rt') as fh:
        for line in fh:
            r = json.loads(line)
            keys = [_dec(k) for k in r['keys']]
            assert [py2_hash(k) for k in keys[:50]] == r['hashes']
            order = py2_order(keys)
            assert order == [_dec(k) for k in r['dict']]
            assert order == [_dec(k) for k in r['set']]


def test_str_float():
    assert py2_str_float(0.1 + 0.2) == '0.3'
    assert py2_str_float(5.0) == '5.0'
    assert py2_str_float(1e16) == '1e+16'
    assert py2_str_float(0.000123456789012345) == '0.000123456789012'
