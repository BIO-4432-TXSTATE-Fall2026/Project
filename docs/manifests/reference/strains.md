# `reference/strains`

Complete RefSeq genomes of 20 HMP target species names (19 species, since *S. bovis*
resolves to *S. equinus*), many strains per species. They let
the catalog's polymorphism filter ask, for each species, which tandem-repeat loci vary in
tract length between strains of that species: `panel` keeps a locus for a species with at
least 10 genomes when the locus is present in at least half of them and carries at least
two distinct tract lengths ([catalog](../../pipeline/catalog.md)).

```sh
pixi run assemblies "Streptococcus pyogenes" ... --out=assemblies.tsv  # 20 species
pixi run new reference/strains --dataset=ncbi \
  --accession=GCF_000010705.1 ...  # one --accession per genome, 334 in all
  --description="Complete RefSeq genomes of the 20 HMP target species, for the catalog's \
polymorphism filter: assemblies NCBI flags as atypical and metagenome-assembled genomes \
excluded, one per strain name, and a seeded sample (seed 1) of 20 per species where more \
remain"
pixi run sync manifests/reference/strains.json
```

334 genomes, about 221 MB as gzipped FASTA and 0.79 billion bases. Every one is a complete
RefSeq assembly fetched by accession from NCBI's public FTP mirror over HTTPS (no account
or API key), with the sequences unmasked, as for [`kit`](kit.md).

## Selection rule

`pixi run assemblies` applies one rule to each species through NCBI's public Datasets v2
REST API, and the rule does not depend on what the genomes contain:

1. RefSeq assemblies (`GCF_`) at the complete-genome level.
2. Without assemblies NCBI flags as atypical.
3. Without metagenome-assembled genomes.
4. One assembly per distinct strain name; where several share one, the most recent release
   date.
5. If more than 20 remain, a random sample of 20 drawn with seed 1 from the candidates
   sorted by accession, so the draw reproduces.

A species with fewer than 20 keeps all of them. The species is a taxon, so NCBI resolves
either name of a renamed species and includes the strains below it.

| Species | Complete, typical, not MAG | One per strain | Selected |
| ------- | ------------------------- | -------------- | -------- |
| *Streptococcus pyogenes* | 484 | 481 | 20 |
| *Streptococcus pneumoniae* | 296 | 289 | 20 |
| *Streptococcus agalactiae* | 248 | 246 | 20 |
| *Streptococcus dysgalactiae* | 67 | 67 | 20 |
| *Streptococcus salivarius* | 65 | 65 | 20 |
| *Streptococcus sanguinis* | 47 | 47 | 20 |
| *Streptococcus oralis* | 33 | 32 | 20 |
| *Streptococcus mitis* | 19 | 19 | 19 |
| *Streptococcus bovis* (resolves to S. equinus) | 15 | 15 | 15 |
| *Streptococcus equinus* | 15 | 15 | 15 |
| *Streptococcus constellatus* | 13 | 13 | 13 |
| *Streptococcus gallolyticus* | 13 | 13 | 13 |
| *Streptococcus infantarius* | 10 | 10 | 10 |
| *Streptococcus anginosus* | 24 | 24 | 20 |
| *Campylobacter coli* | 95 | 94 | 20 |
| *Fusobacterium nucleatum* | 87 | 81 | 20 |
| *Porphyromonas gingivalis* | 50 | 46 | 20 |
| *Prevotella copri* (Segatella copri) | 24 | 24 | 20 |
| *Prevotella melaninogenica* | 14 | 14 | 14 |
| *Veillonella parvula* | 11 | 11 | 11 |

The counts after rules 1 to 3 are the same, because no complete RefSeq assembly of these
species is flagged atypical or metagenome-derived. *S. bovis* is a synonym in NCBI's
taxonomy for *S. equinus*, so both names return the same 15 genomes. The spec holds them
once: the table's selections total 350, 335 distinct. *S. anginosus* J4211
(GCF_001412635.1) is also in [`misclassified`](misclassified.md), and a genome belongs to
one spec, so the spec holds 334 genomes of 19 species. The polymorphism filter counts
genomes per species whatever their spec, so J4211 still counts for *S. anginosus*. A
species under 10 genomes is ineligible for the polymorphism filter; none is here, though
renamed species can split below 10 in the panel (see Traps).

## Traps

- **The lock tracks each genome.** As for `reference/kit`, it records NCBI's MD5.
- **Species follow NCBI's current names.** *Prevotella copri* genomes are named
  *Segatella copri*, and *F. nucleatum* includes genomes NCBI now names
  *F. vincentii*. `taxa` reads the species from each FASTA header, so the panel groups by
  that name.
- **Role.** `taxa` gives `strains` the role `target`, like `reference/hmp-target`.
- **Overlap with `hmp-target`.** The HMP isolates are draft assemblies and the genomes
  here are complete RefSeq assemblies, but a strain can be in both; the panel treats each
  genome as a member.

## Sources

- [NCBI Datasets genome API](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/api/), public
  and free to use
- [NCBI genomes FTP](https://ftp.ncbi.nlm.nih.gov/genomes/all/), public and free to use
