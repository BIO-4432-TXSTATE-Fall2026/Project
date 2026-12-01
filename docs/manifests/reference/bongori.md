# `reference/bongori`

*Salmonella bongori* genomes: the organism of the Salter et al. (2014) dilution series,
and so the project's real-data clonal control. The dilution culture is a single clone, so
at a tandem-repeat locus the *S. bongori* allele is known in advance, and any other allele
the reads show comes from kit contamination or error.

```sh
pixi run new reference/bongori --dataset=ncbi \
  --accession=GCF_000252995.1 ...  # one --accession per genome, 12 in all
  --description="Salmonella bongori genomes: NCTC 12419, the strain of the Salter et al. \
(2014) dilution series, and the other complete RefSeq strains"
pixi run sync manifests/reference/bongori.json
```

12 genomes, about 16 MB as gzipped FASTA. Every one is a complete RefSeq assembly fetched
by accession from NCBI's public FTP mirror over HTTPS (no account or API key), with the
sequences unmasked. A catalog run that finds no lock syncs the spec inside its task, as
it does for [`reference/kit`](kit.md).

## The genomes

NCTC 12419 (`GCF_000252995.1`) is the strain Salter et al. cultured, and so the clonal
control. The other 11 are every other complete RefSeq *S. bongori* assembly with a distinct
strain name that passes the rules of [`reference/strains`](strains.md) (complete genome,
not atypical, not a metagenome-assembled genome, one per strain name). *S. bongori* has 12
such assemblies in all, fewer than the 20 the selection allows, so all are kept and none
is sampled. They are other *S. bongori* diversity, and the polymorphism filter reads them
as the species' strains.

The Methods of Salter et al. name "*Salmonella bongori* strain NCTC-12419"
([`salter-article.md`](../contaminants/salter-article.md)); RefSeq `GCF_000252995.1` is
that strain's complete assembly. The other genomes give a locus's flanks and repeat a
chance to vary between *S. bongori* strains, so a locus that is stable across all of them
is a safer clonal control than one NCTC 12419 alone shows.

## Traps

- **Clone, not community.** Reads from the dilution series are one organism plus
  contamination, so an *S. bongori* locus is expected to call a single allele per
  replicate. More than one is contamination or error, which is what makes it a control.
- **The lock tracks each genome.** As for `reference/kit`, it records NCBI's MD5.

## Sources

- [Salter et al. 2014, BMC Biology](https://doi.org/10.1186/s12915-014-0087-z), "Shotgun
  metagenomics of a pure *S. bongori* culture" and Methods
- [NCBI genomes FTP](https://ftp.ncbi.nlm.nih.gov/genomes/all/), public and free to use
