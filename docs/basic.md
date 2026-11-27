# basic

Predict a factor's direct target genes and whether it activates or represses them, from TF ChIP-seq
peaks plus a differential expression (DE) table. Python 3 port of `BETA basic` 1.0.7 with identical outputs.

## Example Usage

```bash
beta basic AR_peaks.bed -e limma_DHT_vs_veh.txt -k LIM -g hg38 -o AR_beta
beta basic peaks/ -e cuffdiff/gene_exp.diff -k CUF -g mm10           # one run per peak file
beta basic AR_peaks.bed -e deseq2.tsv -k O --info 1,3,7 -g hg38 --gname2
BETA basic -p 3656_peaks.bed -e AR_diff_expr.xls -k LIM -g hg19 -n AR   # BETA 1.0.7 syntax (deprecated)
```

## Arguments

Peak files are the primary input: positional files, globs or directories (files ending in `.bed`,
`.narrowPeak`, `.broadPeak`, `.txt`, `.xls`). BED with ≥ 5 columns (chrom, start, end, name, score); the score
column ranks peaks for `--pn`. 3-column BED is accepted (score 1.0). Invalid inputs are skipped with a message.

| flag | meaning | default |
|---|---|---|
| `-p`, `--peakfile` | (BETA 1.0.7) peak file, same as positional | – |
| `-e`, `--diff_expr`, `--expr` | DE table (required) | – |
| `-k`, `--kind` | `LIM` limma topTable, `CUF` cuffdiff, `BSF` BETA format (id, status, fdr), `O` other (needs `--info`) (required) | – |
| `--info` | 1-based columns `ID,STATUS,FDR` (status = logFC or t; its sign gives up/down) | `1,2,6` LIM, `2,10,13` CUF, `1,2,3` BSF |
| `--gname2`, `--symbols` | IDs in the DE table are gene symbols instead of RefSeq IDs | off |
| `-g`, `--genome` | `hg38`, `hg19`, `hg18`, `mm10`, `mm9` (aliases `grch38`, `grch37`, `ncbi36`, `grcm38`, `ncbim37`) | – |
| `-r`, `--reference` | RefSeq annotation (name, chrom, strand, txStart, txEnd, name2) for other assemblies; needed if no `-g` | bundled |
| `-o`, `--out`, `--output` | output directory | `$PWD/<DATETIME>_beta` (`BETA_OUTPUT` with old syntax) |
| `-n`, `--name` | output file prefix | peak file stem (`NA` with old syntax) |
| `-d`, `--distance` | peaks within this many bp of a TSS contribute | 100000 |
| `--pn`, `--peak-number` | use the top N peaks by score | 10000 |
| `--bl`, `--boundary` | stop at flanking CTCF sites (bundled for hg19, mm9) | off |
| `--bf`, `--boundary-file` | CTCF BED (6 columns) for `--bl` | bundled |
| `--method` | function prediction by regulatory potential `score` or nearest-peak `distance` | `score` |
| `--df`, `--diff-fdr` | FDR cutoff for DE genes | 1 |
| `--da`, `--diff-amount` | top fraction (≤ 1) or number (> 1) of up and of down genes | 0.5 |
| `-c`, `--cutoff` | KS p cutoff for an up/down list to count as targets | 0.001 |
| `--no-plot` | skip the PDF (then R is not needed for `score`) | off |
| `-q`, `--quiet` | no progress messages | off |
| `-h`, `--help` | help | – |

## Output

```
<out>/
  BETA_METADATA.txt                      # date, version, command, all resolved parameters
  <name>_function_prediction.R           # R script of the KS test + plot (identical to BETA 1.0.7)
  <name>_function_prediction.pdf         # cumulative RP-rank curves (needs Rscript)
  <name>_function_prediction.txt         # NEW: KS p-value per list and whether it passed -c
  <name>_uptarget.txt                    # up-regulated direct targets by rank product (if selected)
  <name>_downtarget.txt                  # down-regulated direct targets (if selected)
  <name>_uptarget_associate_peaks.bed     # peaks within -d of each target, with distance and RP
  <name>_downtarget_associate_peaks.bed
```

## Notes

- Outputs are byte-identical to BETA 1.0.7 (bugs included, see `BUGS.md`); only the PDF differs.
- The KS p-values are computed in Python with R 4.0.3's formula (`exp(-2 n D²)`); agreement with R ≤ 1.1e-13 relative.
  R ≥ 4.3 would give exact p-values instead, which is why the port no longer relies on the installed R.
- `--method distance` still runs R (the original jitters the data with R's unseeded RNG: not reproducible).
- Temporaries live in a hidden scratch dir inside `<out>`; Ctrl+C removes a newly created `<out>`.

## TODOs

- Opt-in fixes for the original bugs (`BUGS.md`).
- Accept gzipped peak / DE files.
