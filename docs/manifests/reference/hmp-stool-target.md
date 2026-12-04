# `reference/hmp-stool-target`

Isolate genomes for ten abundant stool genera, the second target spec of the TR locus
catalog. [`hmp-target`](hmp-target.md) covers only oral genera, so without this spec the
panel has no loci for the stool half of the HMP within- versus between-subject test
([`../../protocol-v2.md`](../../protocol-v2.md)). As an `hmp` spec, its genomes get role
`target`.

```sh
pixi run new reference/hmp-stool-target --dataset=hmp --prefix=reference_genomes \
  --include='18147/*.nuc.fsa' ...  # one --include per genome directory, 146 in all
  --exclude='18147/18147.DS264289-DS264342.nuc.fsa' ...  # one per scaffold FASTA, 100 in all
  --description="HMP reference genomes for stool target genera (Alistipes, Bacteroides, \
Bifidobacterium, Coprococcus, Dorea, Eubacterium, Faecalibacterium, Parabacteroides, \
Roseburia, Ruminococcus); nucleotide FASTA, GenBank where no usable FASTA"
pixi run sync manifests/reference/hmp-stool-target.json --no-download
```

The full command, with every glob, is in
[`hmp-stool-target.md`](../../data/derived/hmp-stool-target.md), which also gives the
selection, the genus table and why these genera. Created 2026-12-03 after the user approved
the genus set; 146 files, 641 MB, recorded with `--no-download` (the catalog syncs each
spec's genomes inside its own task).

| Genus            | Genomes |
| ---------------- | ------- |
| Bacteroides      | 70      |
| Bifidobacterium  | 22      |
| Eubacterium      | 15      |
| Ruminococcus     | 10      |
| Parabacteroides  | 9       |
| Faecalibacterium | 5       |
| Alistipes        | 4       |
| Roseburia        | 4       |
| Coprococcus      | 4       |
| Dorea            | 3       |

## Traps

The traps of [`hmp-target`](hmp-target.md) apply: one contig FASTA per genome (the
scaffold FASTA is excluded), and GenBank where no FASTA exists (*Coprococcus eutactus*
`18187`). In addition:

- **Few genomes per species.** By name only *B. fragilis* and *B. longum* reach
  `panel_min_genomes` (10); the catalog counts species by 95% ANI cluster, which can change
  that. Loci of the other species are `ineligible`, which analyses still select, without the
  polymorphism filter.
- **By genus, not site.** Four *Eubacterium* genomes are oral (`33149`, `50511`, `52085`,
  `78563`).
- **The panel changes.** Adding a spec changes `tr-loci.fa`, the locus ids and the
  `nonspecific` checks of existing loci, so every part downstream of the catalog reruns.
