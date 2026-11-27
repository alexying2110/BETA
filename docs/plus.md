# plus

`basic` + motif analysis: Cistrome known motifs are scanned (BETA's `misp` algorithm) in the ±100 bp
window at each target-associated peak centre and in the flanking windows; motifs enriched in the
centre (t-test) and differing between up, down and non-target peaks are reported in an HTML page.
Python 3 port of `BETA plus` 1.0.7 with identical outputs.

## Example Usage

```bash
beta plus AR_peaks.bed -e limma.txt -k LIM -g hg38 -f hg38.fa -t 4 -o AR_plus
BETA plus -p 3656_peaks.bed -e AR_diff_expr.xls -k LIM -g hg19 --gs hg19.fa   # BETA 1.0.7 syntax
```

## Arguments

All `basic` arguments (see `basic.md`), plus:

| flag | meaning | default |
|---|---|---|
| `-f`, `--fasta`, `--gs` | genome FASTA (required). A current `samtools faidx` index (`.fai`) makes indexing instant | – |
| `-g`, `--genome` | also accepts `hg` / `mm` (other human/mouse assemblies, with `-r`) | – |
| `--mn`, `--motif-number` | motifs per HTML table: p cutoff (≤ 1) or count (> 1) | 10 |
| `-t`, `--threads` | threads for the motif scanner | 1 |

## Output

```
<out>/
  ...all basic outputs...
  motifresult/
    betamotif.html, styles.css, script.js, img/<motif>.png
    UP_MOTIFS.txt / DOWN_MOTIFS.txt          # centre vs flanks, per motif (t score, p)
    UP_NON_MOTIFS.txt / DOWN_NON_MOTIFS.txt  # target vs non-target peaks
    DIFFERENTIAL_MOTIF_UP_DOWN.txt           # up vs down (only when both lists are selected)
```

## Notes

- The motif scanner is the original C code run in-process (`beta._misp`), multi-threaded, with the
  same arithmetic; scores are bit-identical to the bioconda `misp` binary.
- t-tests are computed in Python (Welch, as R's `t.test`); the original's text round trip through
  R's 7-digit print and `%.2e` formatting is reproduced.
- Sequence extraction keeps BETA's offset bug (`BUGS.md` #1), and the pairwise tables keep the
  motif/label mismatch (#2).

## TODOs

- Opt-in fixes for `BUGS.md` #1 and #2 (they change which sequences/labels are reported).
- Reuse a scanned genome index across runs.
