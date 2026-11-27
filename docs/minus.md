# minus

Rank genes by regulatory potential (RP) from peaks only: `Sg = Σ exp(-0.5 - 4·d)`, d = |peak centre − TSS| / distance,
over peaks closer than `--distance`. Python 3 port of `BETA minus` 1.0.7 with identical outputs.

## Example Usage

```bash
beta minus AR_peaks.bed -g hg38
beta minus peaks/*.narrowPeak -g mm10 -d 50000 -o rp
BETA minus -p 2723_peaks.bed -g hg19 --bl          # BETA 1.0.7 syntax (deprecated)
```

## Arguments

Peak files: positional files, globs or directories (see `basic.md`).

| flag | meaning | default |
|---|---|---|
| `-p`, `--peakfile` | (BETA 1.0.7) peak file | – |
| `-g`, `--genome` | `hg38`, `hg19`, `hg18`, `mm10`, `mm9` (+ aliases) | – |
| `-r`, `--reference` | RefSeq annotation for other assemblies | bundled |
| `-o`, `--out`, `--output` | output directory | `$PWD/<DATETIME>_beta` |
| `-n`, `--name` | output prefix | peak file stem (`NA` old syntax) |
| `-d`, `--distance` | window around the TSS (bp) | 100000 |
| `--pn`, `--peak-number` | top N peaks by score | 10000 |
| `--bl`, `--boundary` / `--bf` | CTCF boundary limit / file | off / bundled |
| `-q`, `--quiet` | no progress messages | off |
| `-h`, `--help` | help | – |

## Output

```
<out>/
  BETA_METADATA.txt
  <name>_targets.txt                    # genes with RP > 0, ranked (chrom, TSS, TTS, RefSeq, score, strand, symbol)
  <name>_targets_associated_peaks.txt   # every (peak, gene) pair within the window, with distance and peak score
```

## Notes

- Genes are listed in Python 2 dict order in `_targets_associated_peaks.txt`, as in the original (emulated).
- Scores are summed exactly as the original (sequential `math.exp` sum), so they match bit for bit.

## TODOs

- BED output of the targets for genome browsers.
