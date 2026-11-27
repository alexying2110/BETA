"""C extension scanner reproduces the bioconda misp binary's scores exactly."""
import gzip
import os

import numpy as np

from beta import resources
from beta.motif_stats import parse_misp_all
from beta.scan import read_fasta_for_misp, scan_sequences

HERE = os.path.dirname(__file__)


def test_scores_identical(tmp_path):
    ref = tmp_path / 'ref_all'
    with gzip.open(os.path.join(HERE, 'data', 'misp_test_bioconda_all.gz'), 'rb') as src:
        ref.write_bytes(src.read())
    expected = parse_misp_all(str(ref))
    seqs = read_fasta_for_misp(os.path.join(HERE, 'data', 'misp_test.fa'))
    for threads in (1, 2):
        got = scan_sequences(seqs, resources.ref('references', 'cistrome.db'), 0.001, threads)
        assert list(got) == list(expected)
        for motif, vals in got.items():
            assert np.array_equal(vals, np.array([float(v) for v in expected[motif][0]])), motif
