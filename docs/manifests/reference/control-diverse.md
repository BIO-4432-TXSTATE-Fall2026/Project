# `reference/control-diverse`

The diverse method control of the premise gate ([premise.md](../../pipeline/premise.md)): 20
complete RefSeq genomes, 10 of *Streptococcus pneumoniae* and 10 of *Streptococcus
agalactiae*, none of which is in any other reference spec. The panel's loci were selected on
the genomes of the other specs, so these are strains the loci never saw. Each becomes one
pseudo-sample of simulated reads, and the gate's statistic must separate that diversity from
the clonal control.

```sh
pixi run assemblies "Streptococcus pneumoniae" "Streptococcus agalactiae" \
  --max=10 --seed=2 --exclude-specs="manifests/reference/*.json" --out=assemblies.tsv
pixi run new reference/control-diverse --dataset=ncbi \
  --accession=GCF_001095405.2 ...  # one --accession per genome, 20 in all
  --description="Diverse method control of the premise gate: ..."
pixi run sync manifests/reference/control-diverse.json
```

20 genomes, about 13 MB as gzipped FASTA, fetched by accession from NCBI's public FTP mirror
over HTTPS (no account or API key), as for [`strains`](strains.md).

## Selection rule

The rule of [`reference/strains`](strains.md), then an exclusion and a seeded draw:

1. RefSeq assemblies (`GCF_`) at the complete-genome level.
2. Without assemblies NCBI flags as atypical.
3. Without metagenome-assembled genomes.
4. One assembly per distinct strain name; where several share one, the most recent release
   date.
5. Without any accession listed by a spec of `manifests/reference/*.json`. This comes after
   step 4, so a strain whose chosen assembly is already in a spec is dropped, not replaced
   by another assembly of it.
6. A random sample of 10 per species, drawn with seed 2 from the candidates sorted by
   accession.

| Species | Complete, typical, not MAG | One per strain | Not in a reference spec | Selected |
| ------- | ------------------------- | -------------- | ----------------------- | -------- |
| *Streptococcus pneumoniae* | 296 | 289 | 269 | 10 |
| *Streptococcus agalactiae* | 248 | 246 | 226 | 10 |

The exclusion covers the specs present when the selection was made (`hmp-target`, `strains`,
`kit`, `kit-heldout`, `misclassified`, `bongori` and the rest); a spec added later does not
change this one.

## Names

`taxa` names the genomes' species exactly `Streptococcus pneumoniae` and `Streptococcus
agalactiae`, which is the species the control groups are `diverse:<species>` of. The spec's
file name maps to the role `control` in `taxa`, so the genomes are not part of the panel.

## Sources

- [NCBI Datasets genome API](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/api/), public and
  free to use
- [NCBI genomes FTP](https://ftp.ncbi.nlm.nih.gov/genomes/all/)
