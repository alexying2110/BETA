"""End to end on the upstream example data against SHA-256 of the original BETA 1.0.7 outputs."""
import hashlib
import json
import os

import pytest

from beta.cli import main

HERE = os.path.dirname(__file__)
T = os.path.join(HERE, '..', 'BETA_test_data')
GOLDEN = json.load(open(os.path.join(HERE, 'data', 'golden_sha256.json')))
CASES = {
    'smoke_basic': ['basic', T + '/3656_peaks.bed', '-e', T + '/AR_diff_expr.xls', '-k', 'LIM', '-g', 'hg19',
                    '-n', 'AR', '--da', '500', '--info', '1,2,6'],
    'smoke_minus': ['minus', T + '/3656_peaks.bed', '-g', 'hg19', '-n', 'AR'],
    'smoke_bl': ['basic', T + '/3656_peaks.bed', '-e', T + '/AR_diff_expr.xls', '-k', 'LIM', '-g', 'hg19',
                 '-n', 'ARbl', '--bl'],
    'smoke_cuf': ['basic', T + '/349_peaks.bed', '-e', T + '/CUF_expr.diff', '-k', 'CUF', '-g', 'hg19',
                  '-n', 'CUF', '--da', '1000'],
}


@pytest.mark.parametrize('case', sorted(CASES))
def test_identical_to_original(case, tmp_path):
    out = tmp_path / case
    assert main(CASES[case] + ['-o', str(out), '-q', '--no-plot']) == 0
    for fname, digest in GOLDEN[case].items():
        assert hashlib.sha256((out / fname).read_bytes()).hexdigest() == digest, fname


def test_no_args_prints_usage(capsys):
    assert main([]) == 1
    assert 'subcommands' in capsys.readouterr().out


def test_bad_genome(tmp_path):
    assert main(['minus', T + '/3656_peaks.bed', '-g', 'hg42', '-o', str(tmp_path / 'x')]) == 1
