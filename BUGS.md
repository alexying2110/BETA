# Bugs found in BETA 1.0.7 (kept in the port)

The Python 3 port reproduces BETA 1.0.7 (suwangbio/BETA `BETA_1.0.7`, = bioconda `cistrome_beta` 1.0.7)
byte for byte, so the bugs below are **kept by default**. None has a fix flag yet (see TODO at the end).
File/line references are to `BETA_1.0.7/BETA/`.

## Affecting results

| # | Where | What | Impact | Repro |
|---|---|---|---|---|
| 1 | `fastafrombed.py` `get_length`/`seeker` | The "line width" used to skip newlines is computed from byte/line counts between headers taken in **name-sorted** order (not file order) and includes the newline. Whenever it comes out as 51 for 50-bp lines, `start // 51` newlines are skipped instead of `start // 50`, shifting the extracted window downstream by ~start/2550 bp (≈ 39 kb at 100 Mb). Whether a chromosome is hit depends on the FASTA's chromosome order. | `plus`: motif scan runs on wrong sequences for affected chromosomes. | compare `GenomeIndex.entries[c].width` with the true line length; for UCSC hg19.fa most are 50 by luck (intervening header lines pull the ratio under 51). |
| 2 | `motif_scan.py:392-431` (`statistical_test`, pair tests) | Loops `i` over the motifs that passed the species filter but labels row `i` with `motifs[i]` (the i-th motif of the *unfiltered* dict order) and re-applies the species filter to that label. After the first skipped motif, IDs/symbols/PSSMs are paired with another motif's t-test. | `UP_NON_MOTIFS.txt`, `DOWN_NON_MOTIFS.txt`, `DIFFERENTIAL_MOTIF_UP_DOWN.txt` and the HTML parts 3–5 are mislabeled; result depends on Python 2 dict order (emulated in `py2compat.py`). | smoke plus: `UP_MOTIFS.txt` has 729 motifs, `UP_NON_MOTIFS.txt` 525. |
| 3 | `expr_combine.py:307` | Binding genes are ranked by the RP score **string** (`'9.5' > '10.2'`). | Binding rank (and so the rank product / target order) is wrong whenever scores have different numbers of integer digits. | any run with RP ≥ 10 and < 10. |
| 4 | `expr_combine.py:364` | `genenumber = bgtotal[p]` with `p` = position in the *selected* list: if only `downregulate` is selected it is normalised by the number of **up** genes. | Rank-product values in `_downtarget.txt` are scaled wrongly (order unaffected). | input where only the down list passes `-c`. |
| 5 | `Up_Down_score.py:77-82` | `try: refscores[..].append; symbolscores[..].append / except: reset both` — when a new RefSeq ID shares a symbol seen before, the symbol's list is reset (and vice versa). | `--gname2` RP ranks use incomplete score lists. | — |
| 6 | `Up_Down_score.py:92` | Symbols are sorted by their *list* of scores (`symbolscores`) instead of the max (`symbolscore`). | `--gname2` function-prediction ranks differ from the documented method. | — |
| 7 | `Up_Down_distance.py:112` | Distance method measures from `txStart` for both strands. | `--method distance` wrong for minus-strand genes. | — |
| 8 | `Up_Down_distance.py` R code | `ks.test(jitter(d), jitter(dbg))` without `set.seed`. | `--method distance` p-values (and target selection near the cutoff) are not reproducible. | run twice. |
| 9 | `expr_combine.py:64` | `strip('"_at"')` strips the *characters* `"`, `_`, `a`, `t` from both ends, not the suffix `_at`. | IDs/symbols beginning or ending with lowercase a/t or `_` are mangled (mouse symbols, e.g. `Tet1` → `Tet1` ok but `Nat` → `N`). | `--gname2` with mouse symbols. |
| 10 | `motif_scan.py:54-60` | Target-file line count (used for the top-50% motif gene subset) includes the header line. | Off-by-one in the motif gene subset. | — |
| 11 | `motif_scan.py:118-126` | A peak assigned to both an up and a down target goes to the gene with the smaller **signed** distance. | Peaks downstream of one TSS always lose; asymmetric. | — |
| 12 | `misp/misp.c` `lookahead_filter` | Reads one `double` past the end of a `malloc` block (`good[len-q]`, and `good[0]` when `len == q`): undefined behaviour in the look-ahead bound. | Could change hit scores. **Changed** in the port: the slot is defined as 0.0 (the mathematically intended bound); scores identical to the bioconda binary on all gate data (1041 motifs × 755 seqs + both plus cases). | `cc -fsanitize=address misp.c motif.c -lz -lm`. |
| 13 | `misp/misp.c` `for(; pssm->next != NULL; ...)` | The last motif of `cistrome.db` is never scanned. | One motif missing from all tables. | — |
| 14 | `misp/misp.c` `compare` | qsort comparator never returns 0, so tie order is C-library specific. | Possible last-digit differences between platforms (none seen on macOS x86_64 vs arm64). | — |

## Crashes / error handling (port raises a clear error and exits 1)

* `--da` larger than the number of up or down genes → `IndexError` (`expr_combine.py:117`).
* A selected list with no gene having both ranks → `NameError`/write to closed file (`permp.py:32-44`).
* No binding gene among the selected list → `IndexError` (`expr_combine.py:311`).
* Malformed peak file → original logged an error and then crashed on a non-existent `<file>.5c.bed`.
* Bad expression file → `sys.exit()` i.e. **exit code 0** (`fileformat_check.py`); port exits 1.
* Only the **last** line of the peak file is format-checked, and the tab checks are no-ops (`if not is_5tab_delimite:` tests a function object). Kept.

## Minor / cosmetic

* `upvsdown_motif.txt` header contains a literal backslash-t (`DNA BindDom\tPSSM`). Kept.
* R script prints the background vector's only element twice when it has one element. Kept.
* README says the default prefix is the peak-file name; the code uses `NA`. Kept for the legacy CLI; the new CLI uses the file stem.
* `CHROM_CONVERT` maps `chrX` twice (`chr10`, then `chrX`; the latter wins). Harmless.
* 3-column BED conversion is written next to the *input* file. Port writes it to its scratch dir (no output change).

## Performance bugs (fixed, no output change)

* O(n²) `x in list` in `PScore.ScoreCalc` (peak dedup), `expr_combine.combine` (`gene in pkeys`),
  `Up_Down_score.assign_score_to_gene_sets` (`gene in score.keys()`), `motif_scan.getpeaks`.
* Every gene scanned every peak of its chromosome (O(genes × peaks)).
* `plus`: 2–3 `Rscript` launches per motif per test (`os.popen` called repeatedly) → thousands of R start-ups.
* `plus`: genome FASTA re-read line by line for each of the 9 region files; motif-logo zip (37 MB)
  unzipped up to 5 times; `misp` re-read and re-encoded all sequences for each of ~1000 motifs and called
  `srand(time(NULL))` per sequence.

## TODO
Offer opt-in fixes (`--fix-bugs` or one flag per item) for 1–11, defaulting to the original behaviour.
