# `gihawi-labels.tsv`

For each genus that Gihawi et al. (2023) tabulate, the average read count per sample in
the Poore et al. analysis of TCGA, the same count in their re-analysis, and whether the
two agree. It is the label set for checking a contaminant or classifier method against a
published disagreement over the same data. Source and rebuild cost are in
[`../README.md`](../README.md); this page is about what the labels mean.

Rebuild with the CLI, never by hand, after syncing `contaminants/gihawi-supplement`:

```sh
pixi run extract manifests/contaminants/gihawi-supplement.json --profile gihawi
```

## Shape

126 rows, one per genus and cancer type, 5 columns, read from Tables S1 to S7 of
`mbio.01607-23-s0003.docx`. Tables S1 to S4 are bladder cancer (BLCA) and S5 to S7 head
and neck cancer (HNSC).

| Column | Is |
| ------ | -- |
| `genus` | genus name as the table gives it |
| `cancer` | `BLCA` or `HNSC`, from the table's caption |
| `poore_reads` | average reads per sample, Poore et al. |
| `reanalysis_reads` | average reads per sample, Gihawi et al. |
| `label` | `inflated`, `concordant`, or `deflated`, defined below |

## What the label is

`inflated` means the Poore et al. count is at least ten times the re-analysis count,
`deflated` the reverse, and `concordant` anything closer. A genus with reads in only one
analysis is inflated or deflated at any ratio, unless both averages are under one read
per sample, which is `concordant`. The tenfold cut is this project's choice, not the
paper's: the paper argues from the tables' magnitudes, and a tenfold gap is well beyond
the rounding and noise between two averages. 97 rows are `inflated` (61 BLCA, 36 HNSC),
26 `concordant`, and 3 `deflated`, all BLCA.

## Four traps

**The rows are the top 20 of seven rankings, not a sample of genera.** The tables rank
by Poore et al. abundance, by re-analysis abundance, and by classifier weight, so genera
that are abundant or discriminating in Poore et al. are over-represented, and ones that
disagree are over-represented among them. The label set says which genera are inflated,
not how often a genus is.

**A genus is one row per cancer type.** Several genera appear in more than one table of
the same cancer type, with counts that agree to within rounding, and are collapsed to one row. A genus
in both cancer types has two rows, with different counts.

**The source has typos, and the code reads through them.** One count is written with a
decimal comma, which is read as a point. Two tables round the same average differently
(34.5 and 35), so repeats within half a read count as agreeing and the first table's
value is kept. A larger disagreement stops the extract rather than choosing silently.

**Counts are averages over samples, not totals.** BLCA averages over 129 primary tumor
and 27 solid tissue normal samples, HNSC over 334 samples, so a count below one means
most samples had none.
