# `reference/bongori`

*Salmonella bongori* genomes: the organism of the Salter et al. (2014) dilution series,
and so the project's real-data clonal control. The dilution culture is a single clone, so
at a tandem-repeat locus the *S. bongori* allele is known in advance, and any other allele
the reads show comes from kit contamination or error.

```sh
pixi run new reference/bongori --dataset=slacken \
  --accession=GCF_000252995.1 ...  # one --accession per genome, 6 in all
  --description="Salmonella bongori genomes: NCTC 12419, the strain of the Salter et al. \
(2014) dilution series, and five other complete RefSeq assemblies"
pixi run sync manifests/reference/bongori.json
```

6 genomes, about 27 MB. Every one is a complete RefSeq assembly cut by byte range out of
the `slacken` bacterial library (RefSeq release 224), so the library is never downloaded.
**Sync on a compute node**: the first slacken sync fetches the library's index files,
about 725 MB, to find where each genome starts. The spec has no lock until then. A
catalog run that finds no lock syncs the spec inside its task, as it does for
[`reference/kit`](kit.md).

## The genomes

| Accession | Strain | Role |
| --------- | ------ | ---- |
| `GCF_000252995.1` | NCTC 12419 | The strain Salter et al. cultured; the clonal control |
| `GCF_000439255.1` | N268-08 | Other *S. bongori* diversity |
| `GCF_002211925.1` | SA19983605 | Other *S. bongori* diversity |
| `GCF_000709535.1` | RKS3044 | Other *S. bongori* diversity |
| `GCF_014338425.1` | CFSAN001045 | Other *S. bongori* diversity |
| `GCF_013138145.1` | 08-0158 | Other *S. bongori* diversity |

The Methods of Salter et al. name "*Salmonella bongori* strain NCTC-12419"
([`salter-article.md`](../contaminants/salter-article.md)); RefSeq `GCF_000252995.1` is
that strain's complete assembly. The other five are complete assemblies of distinct
strains (two further CFSAN000510 entries are the same strain and are left out). They give
a locus's flanks and repeat a chance to vary between *S. bongori* strains, so a locus
that is stable across all six is a safer clonal control than one NCTC 12419 alone shows.

## Traps

- **Clone, not community.** Reads from the dilution series are one organism plus
  contamination, so an *S. bongori* locus is expected to call a single allele per
  replicate. More than one is contamination or error, which is what makes it a control.
- **The lock tracks the library, not the genome.** As for `reference/kit`, a rebuilt
  library marks every genome changed even when the sequence did not move.
- **Kraken headers.** Sequence headers keep the `kraken:taxid|<taxid>|` prefix.

## Sources

- [Salter et al. 2014, BMC Biology](https://doi.org/10.1186/s12915-014-0087-z), "Shotgun
  metagenomics of a pure *S. bongori* culture" and Methods
- [Slacken metagenomic reference libraries, Registry of Open Data on AWS](https://registry.opendata.aws/slacken/)
