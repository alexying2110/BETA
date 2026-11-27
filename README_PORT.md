# BETA 2 (Python 3 port of BETA 1.0.7)

BETA (Binding and Expression Target Analysis; Wang et al. 2013, *Nat Protoc* 8:2502) integrates TF ChIP-seq
peaks with differential expression to predict direct targets and activating/repressive function.
This fork (`optimize` branch) is a Python 3 port of BETA 1.0.7 whose outputs are **byte-identical**
to the original (bugs included: `BUGS.md`), and 12–100× faster (`bench/RESULTS.md`).

```bash
pip install .            # builds the C motif scanner extension; needs numpy, scipy; R only for PDFs
beta basic peaks.bed -e limma.txt -k LIM -g hg38 -o out
beta plus  peaks.bed -e limma.txt -k LIM -g hg38 -f hg38.fa -t 4
beta minus peaks.bed -g hg38
BETA basic -p peaks.bed -e limma.txt -k LIM -g hg19     # old syntax still works
```

Docs: `docs/basic.md`, `docs/plus.md`, `docs/minus.md`. Tests: `pytest tests`.
Layout: `src/beta/` (`cli`, `pipeline`, `regpotential`, `expression`, `function_test`, `associate`,
`fasta`, `scan` + `misp/misp_core.c`, `motif`, `motif_stats`, `py2compat`). The untouched original
is kept in `BETA_1.0.7/` for reference.
