include { SRA_RUN_METADATA } from './modules/preprocess/sra_metadata'
include { TR_CATALOG } from './modules/preprocess/tr_catalog'
include { TR_SWEEP } from './modules/preprocess/tr_sweep'
include { TR_LOCI } from './modules/pipeline/tr_loci'
include { TR_MASK } from './modules/pipeline/tr_mask'
include { TR_SCREEN as SCREEN_HUMAN } from './modules/pipeline/tr_screen'
include { TR_SCREEN as SCREEN_MOCK } from './modules/pipeline/tr_screen'
include { GENOME_SPECIES } from './modules/pipeline/genome_species'
include { GENOME_TAXA as HELDOUT_TAXA } from './modules/pipeline/genome_taxa'
include { GENOTYPE } from './modules/pipeline/genotype'
include { TR_PANEL } from './modules/pipeline/tr_panel'
include { TR_FILTER } from './modules/pipeline/tr_filter'
include { FILTER_SUMMARY } from './modules/pipeline/filter_summary'
include { TR_ALLELES } from './modules/pipeline/tr_alleles'
include { TR_ALLELES as SPIKE_ALLELES } from './modules/pipeline/tr_alleles'
include { ALLELE_TABLE } from './modules/pipeline/allele_table'
include { ALLELE_TABLE as SPIKE_TABLE } from './modules/pipeline/allele_table'
include { SIMULATE_READS } from './modules/pipeline/simulate_reads'
include { SIMULATE_READS as SIMULATE_HELDOUT } from './modules/pipeline/simulate_reads'
include { SIMULATE_READS as SIMULATE_DIVERSE } from './modules/pipeline/simulate_reads'
include { SIMULATE_READS as SIMULATE_CLONAL } from './modules/pipeline/simulate_reads'
include { TR_GATE as CONTROL_GATE } from './modules/pipeline/tr_gate'
include { TR_ALLELES as CONTROL_ALLELES } from './modules/pipeline/tr_alleles'
include { ALLELE_TABLE as CONTROL_TABLE } from './modules/pipeline/allele_table'
include { CONTROL_GROUPS } from './modules/pipeline/control_groups'
include { TR_GATE } from './modules/pipeline/tr_gate'
include { SPIKE_CHECK } from './modules/pipeline/spike_check'
include { SPIKE_MIX } from './modules/pipeline/spike_mix'
include { SAMPLE_TABLE } from './modules/pipeline/sample_table'
include { ENTROPY } from './modules/pipeline/entropy'
include { STUTTER } from './modules/pipeline/stutter'
include { HYPOTHESES } from './modules/pipeline/hypotheses'
include { PREMISE } from './modules/pipeline/premise'
include { CLASSIFY_FEATURES } from './modules/pipeline/classify_features'
include { CLASSIFY_TRAIN } from './modules/pipeline/classify_train'
include { SALTER_ABUNDANCE } from './modules/pipeline/salter_abundance'
include { DECONTAM } from './modules/pipeline/decontam'
include { BASELINE_COMPARE } from './modules/pipeline/baseline_compare'
include { notifyRun; announceStart; announceDone } from './modules/notify'

// A genome spec's lockfile, or nothing if the spec has never been synced. The catalog
// processes sync inside the task, which writes the lock there, so a spec such as
// reference/kit can be cataloged before anyone has synced it by hand. A missing file
// cannot be staged, and an empty list stages nothing.
def specLock(spec) {
    def lock = file("${spec.parent}/${spec.simpleName}.lock.json")
    return lock.exists() ? lock : []
}

// A spec named relative to manifests/, as the pipeline's parameters name them:
// `reference/kit` is manifests/reference/kit.json.
def manifestSpec(name) {
    return file("${projectDir}/../manifests/${name.trim()}.json", checkIfExists: true)
}

// Preprocessing: rebuild the committed tables in data/derived/ from their upstream
// catalogs. A stage of its own rather than part of the analysis, because its outputs are
// committed and rebuilding them is a rare, deliberate act.
//
// `--preprocess` picks which part runs. Not a convenience: the tables need a 2.3 GB
// metadata freeze and the catalog needs up to a gigabyte of genomes, so asking for one
// and getting both is an expensive accident. The default is still everything.
workflow PREPROCESS {
    main:
    tables = channel.empty()
    catalog = channel.empty()
    beds = channel.empty()
    sweep = channel.empty()

    if (params.preprocess in ['all', 'tables']) {
        spec = file(params.sra_metadata_spec, checkIfExists: true)
        lock = file("${spec.parent}/${spec.simpleName}.lock.json", checkIfExists: true)
        sample_locks = files(params.hmp_sample_locks, checkIfExists: true)

        // The spec is passed as a channel rather than a value so its arrival can be
        // tapped; the phase has one task either way.
        SRA_RUN_METADATA(announceStart(channel.of(spec), 'SRA run metadata'),
                         lock, sample_locks, params.hmp_sra_runs_table,
                         params.salter_study, params.salter_runs_table,
                         file("${projectDir}/../manifests/${params.clone_spec}.lock.json",
                              checkIfExists: true),
                         params.clone_runs_table)

        tables = announceDone(SRA_RUN_METADATA.out.hmp.mix(SRA_RUN_METADATA.out.salter,
                                                     SRA_RUN_METADATA.out.clone),
                              'SRA run metadata')
    }

    if (params.preprocess == 'sweep') {
        sweep_spec = file(params.catalog_spec, checkIfExists: true)
        sweep_lock = specLock(sweep_spec)

        TR_SWEEP(announceStart(channel.of(sweep_spec), 'TR sweep'),
                 sweep_lock, params.catalog_profile, params.sweep_max_extensions,
                 params.sweep_identities,
                 params.sweep_seed_units, params.sweep_seed_lengths,
                 params.catalog_genome_from, params.sweep_table)

        sweep = announceDone(TR_SWEEP.out.sweep, 'TR sweep')
    }

    if (params.preprocess in ['all', 'catalog']) {
        genome_spec = file(params.catalog_spec, checkIfExists: true)
        genome_lock = specLock(genome_spec)

        // Nextflow refuses a null `val` input, so an unset threshold crosses as ''.
        identity = params.catalog_min_identity == null ? '' : params.catalog_min_identity
        seed_units = params.catalog_min_seed_units == null ? '' : params.catalog_min_seed_units
        seed_length = params.catalog_min_seed_length == null ? '' : params.catalog_min_seed_length
        max_extension = params.catalog_max_extension == null ? '' : params.catalog_max_extension

        TR_CATALOG(announceStart(channel.of(tuple(genome_spec, genome_lock,
                                                  params.catalog_table, params.catalog_bed)),
                                 'TR catalog'),
                   params.catalog_profile, identity, seed_units, seed_length, max_extension,
                   params.catalog_genome_from)

        catalog = announceDone(TR_CATALOG.out.catalog, 'TR catalog')
        beds = TR_CATALOG.out.bed
    }

    emit:
    tables = tables
    catalog = catalog
    beds = beds
    sweep = sweep
}

// The reference catalog: the loci the gate looks for, and the panel they are filtered to.
// One TR_CATALOG task per spec in `--panel_specs`, merged by TR_LOCI into loci that are the
// same across genomes, then screened against human (excluded) and the mock community
// (annotated) before TR_PANEL writes the gate's reference. docs/workflows/pipeline/README.md
// has the design.
workflow CATALOG {
    main:
    panel_specs = params.panel_specs.tokenize(',').collect { name -> manifestSpec(name) }
    // A spec never synced has no lock yet; its task syncs and writes one.
    panel_locks = panel_specs.collect { spec ->
        file("${spec.parent}/${spec.simpleName}.lock.json")
    }.findAll { lock -> lock.exists() }

    // Nextflow refuses a null `val` input, so an unset threshold crosses as ''.
    identity = params.catalog_min_identity == null ? '' : params.catalog_min_identity
    seed_units = params.catalog_min_seed_units == null ? '' : params.catalog_min_seed_units
    seed_length = params.catalog_min_seed_length == null ? '' : params.catalog_min_seed_length
    max_extension = params.catalog_max_extension == null ? '' : params.catalog_max_extension

    // Each spec carries its own output names, so the tables do not overwrite each other.
    // `auto` names a spec's genomes by its layout: HMP by directory, the rest by file.
    specs = channel.fromList(panel_specs).map { spec ->
        tuple(spec, specLock(spec), "tr-catalog.${spec.simpleName}.tsv",
              "tr-catalog.${spec.simpleName}.bed")
    }
    TR_CATALOG(announceStart(specs, 'TR catalog'),
               params.catalog_profile, identity, seed_units, seed_length, max_extension, 'auto')

    TR_LOCI(announceDone(TR_CATALOG.out.catalog, 'TR catalog').collect(),
            panel_specs, panel_locks,
            params.filter_flank, params.loci_anchor, params.loci_max_rep_length,
            params.loci_anchor_mismatches)

    human_spec = manifestSpec(params.screen_human_spec)
    mock_spec = manifestSpec(params.screen_mock_spec)
    // The human screen can read the reference with its repeat tracts masked; the mock screen
    // and the panel always read the unmasked one.
    human_reference = TR_LOCI.out.fasta
    if( params.screen_mask_tract ) {
        TR_MASK(TR_LOCI.out.fasta, TR_LOCI.out.table)
        human_reference = TR_MASK.out.fasta
    }
    SCREEN_HUMAN(announceStart(human_reference, 'TR screen'), human_spec, specLock(human_spec),
                 params.screen_fragment, params.screen_overlap,
                 params.filter_k, params.filter_hdist)
    SCREEN_MOCK(TR_LOCI.out.fasta, mock_spec, specLock(mock_spec),
                params.screen_fragment, params.screen_overlap,
                params.filter_k, params.filter_hdist)

    hmp_list_spec = manifestSpec(params.taxa_hmp_list_spec)
    // The diverse control is clustered with the panel, so a control species and the panel's
    // species of one ANI cluster carry one name.
    diverse = manifestSpec(params.controls_diverse_spec)
    species_specs = panel_specs + [diverse]
    species_locks = species_specs.collect { spec ->
        file("${spec.parent}/${spec.simpleName}.lock.json")
    }.findAll { lock -> lock.exists() }
    GENOME_SPECIES(species_specs, species_locks, hmp_list_spec, specLock(hmp_list_spec))

    // Every locus searched in every genome of each spec, for the multicopy and nonspecific
    // labels.
    GENOTYPE(channel.fromList(panel_specs).map { spec -> tuple(spec, specLock(spec)) },
             TR_LOCI.out.table.first(), params.loci_anchor_mismatches)

    TR_PANEL(TR_LOCI.out.table, TR_LOCI.out.fasta,
             SCREEN_HUMAN.out.screen, SCREEN_MOCK.out.screen, GENOME_SPECIES.out.table,
             GENOTYPE.out.genotypes.collect(),
             params.panel_min_genomes, params.panel_min_presence, params.panel_min_alleles)

    emit:
    catalogs = TR_CATALOG.out.catalog
    beds = TR_CATALOG.out.bed
    loci = TR_LOCI.out.table.mix(TR_LOCI.out.fasta, TR_LOCI.out.stats,
                                  GENOME_SPECIES.out.table, GENOME_SPECIES.out.control_table,
                                  GENOME_SPECIES.out.clusters, GENOME_SPECIES.out.overlap)
    screens = SCREEN_HUMAN.out.screen.mix(SCREEN_MOCK.out.screen)
    genotypes = GENOTYPE.out.genotypes.mix(GENOTYPE.out.summary)
    panel = announceDone(TR_PANEL.out.table.mix(TR_PANEL.out.gate, TR_PANEL.out.species), 'TR panel')
    panel_table = TR_PANEL.out.table
    gate_fasta = TR_PANEL.out.gate
    taxa = GENOME_SPECIES.out.table
    control_taxa = GENOME_SPECIES.out.control_table
}

// The samples of every `*-confirmation` lock, the held-out half of the HMP split. They are
// read once, at the confirmation test, so the filter part refuses any of them, whichever
// lock or glob brought it in (the whole-site locks hold them too), unless
// `--filter_confirmation true`.
def confirmationSamples() {
    def held = [] as Set
    files("${projectDir}/../manifests/hmp/*-confirmation.lock.json").each { lock ->
        lock.splitJson(path: 'files').each { record ->
            held << record.key.tokenize('/').last().tokenize('.').first()
        }
    }
    return held
}

// The streaming read filter: each HMP sample streamed from S3 through a k-mer gate built
// from the panel, keeping only the reads that touch a locus. The samples are 1.77 TB
// compressed and ~6.5 TB of FASTQ, so nothing is downloaded: TR_FILTER owns the stream,
// one task per sample. docs/workflows/pipeline/README.md has the design.
//
// Run on its own, the gate's reference is the one an earlier `catalog` run published;
// run with it, the one it just built.
workflow FILTER {
    take:
    gate_fasta

    main:
    held_out = params.filter_confirmation ? [] as Set : confirmationSamples()
    // The samples come from the lockfiles rather than a list here: a lock is what was
    // planned against, and its ETags are what the stream is checked against. A body
    // site's spec sits beside its lock, and `filter` reads both.
    // One file per site rather than a brace glob: Nextflow leaves a one-site `{x}`
    // unexpanded, and a site named wrongly should say which one.
    hmp_locks = params.filter_sample_locks
        ? channel.fromPath(params.filter_sample_locks, checkIfExists: true)
        : channel.fromList(params.filter_body_sites.tokenize(',')).map { site ->
            file("${projectDir}/../manifests/hmp/${site.trim()}.lock.json",
                 checkIfExists: true)
        }
    // SRA specs add one sample per run, named by its accession, to the HMP samples. Each
    // run is fetched into its task and unpacked there, so nothing is streamed.
    sra_locks = channel.fromList(params.filter_sra_specs.tokenize(',')).map { name ->
        def spec = manifestSpec(name)
        file("${spec.parent}/${spec.simpleName}.lock.json", checkIfExists: true)
    }
    locks = hmp_locks.mix(sra_locks)
    samples = locks.flatMap { lock ->
        def spec = file("${lock.parent}/${lock.name.replace('.lock.json', '.json')}",
                        checkIfExists: true)
        lock.splitJson(path: 'files').collect { record ->
            def sample = record.key.tokenize('/').last().tokenize('.').first()
            if (sample in held_out) {
                error("'${sample}' of ${lock.name} is a confirmation sample; the filter part " +
                      'reads one only with --filter_confirmation true')
            }
            tuple(sample, spec, lock, record.key, record.etag)
        }
    }

    // Nextflow refuses a null `val` input, so no cap crosses as ''.
    max_reads = params.filter_max_reads == null ? '' : params.filter_max_reads

    TR_FILTER(announceStart(samples, 'TR filter'), gate_fasta.first(),
              params.filter_k, params.filter_hdist, params.filter_threads,
              params.filter_decompressor, max_reads)

    FILTER_SUMMARY(TR_FILTER.out.counts.collect(), params.filter_summary_table)

    emit:
    reads = announceDone(TR_FILTER.out.reads, 'TR filter')
    counts = TR_FILTER.out.counts
    summary = FILTER_SUMMARY.out.summary
}

// Allele calling: each sample's gated reads turned into repeat lengths per panel locus, and
// every sample's table gathered into one. The reads' headers name the panel loci they
// matched, so the panel table is all the caller needs beside them. See
// docs/workflows/pipeline/README.md.
//
// Run on its own, the reads are the ones an earlier filter run published.
workflow ALLELES {
    take:
    reads                  // paths of <sample>.loci.fastq.gz
    panel_table

    main:
    // The panel's anchors are `loci_anchor` long; the caller matches that many unless told
    // otherwise. Nextflow refuses a null `val` input, so the whole anchor crosses as ''.
    anchor = params.alleles_anchor == null ? params.loci_anchor : params.alleles_anchor
    samples = reads.map { file -> tuple(file.name.replace('.loci.fastq.gz', ''), file) }

    TR_ALLELES(announceStart(samples, 'TR alleles'), panel_table.first(), anchor,
               params.alleles_mismatches, params.alleles_max_read_length, false)
    ALLELE_TABLE(TR_ALLELES.out.alleles.collect(), TR_ALLELES.out.stats.collect(),
                 params.alleles_table, params.alleles_stats_table)

    emit:
    alleles = announceDone(ALLELE_TABLE.out.alleles, 'TR alleles')
    stats = ALLELE_TABLE.out.stats
}

// The spike-in benchmark: reads simulated from the kit genomes go through the gate and the
// caller as a sample's do, and their alleles, whose true lengths the panel records, are
// scored (SPIKE_CHECK). A large pool of reads per genome is called with its fragments kept,
// and SPIKE_MIX draws from each pool independently for every host, mixing kit-like batches
// of genomes into the hosts' alleles as labelled contaminants, each fragment shifted by the
// S. bongori stutter profile. The mix reads the hosts' allele table, which an earlier alleles
// run published unless the alleles part runs too, and the genome taxa that name the kit genera.
// The held-out genomes of `spike_heldout_spec`, which the panel was not built from, are
// simulated at the pool size only, named by their own taxa table, and mixed in as batches of
// their own, so the benchmark also covers contaminants the panel does not match exactly.
workflow SPIKE {
    take:
    gate_fasta
    panel_table
    host_alleles
    taxa
    profile

    main:
    spec = manifestSpec(params.spike_spec)
    anchor = params.alleles_anchor == null ? params.loci_anchor : params.alleles_anchor
    hosts = params.spike_hosts == null ? '' : params.spike_hosts

    SIMULATE_READS(announceStart(channel.of(spec), 'Spike-in reads'), specLock(spec),
                   params.spike_reads, params.spike_pool, params.spike_seed, '', 1)
    reads = SIMULATE_READS.out.reads.flatten()
    taxa_tables = taxa
    if (params.spike_heldout_spec != null) {
        heldout = manifestSpec(params.spike_heldout_spec)
        SIMULATE_HELDOUT(channel.of(heldout), specLock(heldout), '', params.spike_pool,
                         params.spike_seed, '', 1)
        reads = reads.mix(SIMULATE_HELDOUT.out.reads.flatten())
        hmp_list_spec = manifestSpec(params.taxa_hmp_list_spec)
        HELDOUT_TAXA(heldout, specLock(heldout), hmp_list_spec, specLock(hmp_list_spec))
        taxa_tables = taxa.mix(HELDOUT_TAXA.out.table)
    }

    simulated = reads.map { file ->
        tuple(file.name.replace('.fastq.gz', ''), file)
    }
    TR_GATE(simulated, gate_fasta.first(), params.filter_k, params.filter_hdist)

    gated = TR_GATE.out.reads.map { file -> tuple(file.name.replace('.loci.fastq.gz', ''), file) }
    SPIKE_ALLELES(gated, panel_table.first(), anchor, params.alleles_mismatches,
                  params.alleles_max_read_length, true)
    SPIKE_TABLE(SPIKE_ALLELES.out.alleles.collect(), SPIKE_ALLELES.out.stats.collect(),
                params.spike_alleles_table, params.spike_stats_table)

    SPIKE_CHECK(panel_table.first(), SPIKE_TABLE.out.alleles, SPIKE_TABLE.out.stats)
    pools = SPIKE_ALLELES.out.fragments
        .filter { file -> file.name.endsWith("@${params.spike_pool}.fragments.tsv.gz") }
        .collect()
    SPIKE_MIX(panel_table.first(), host_alleles.first(), pools, taxa_tables.collect(), profile, hosts,
              params.spike_host_pattern, params.spike_reads, params.spike_seed,
              params.spike_duplicates, params.spike_alpha, params.spike_cross)

    emit:
    check = announceDone(SPIKE_CHECK.out.check, 'Spike-in check')
    mixed = SPIKE_MIX.out.alleles.mix(SPIKE_MIX.out.labels, SPIKE_MIX.out.batches,
                                      SPIKE_MIX.out.recruitment)
    mixed_alleles = SPIKE_MIX.out.alleles
    mixed_labels = SPIKE_MIX.out.labels
    tables = SPIKE_TABLE.out.alleles.mix(SPIKE_TABLE.out.stats)
}

// The premise gate's method controls: pseudo-samples simulated from complete genomes with the
// spike-in simulator, gated and called like real samples, and published as an allele table
// and a sample-to-group table for `hmp_project entropy premise`. The diverse control is one
// pseudo-sample per genome of `controls_diverse_spec`, named by accession. The clonal control
// is `controls_clonal_replicates` independent draws of the genome `controls_clonal_accession`
// of `controls_clonal_spec`, named `clonal-01`, `clonal-02`, ...; draw `i` is seeded
// `controls_seed + i - 1`. Every pseudo-sample is `controls_reads` read pairs. The groups are
// named from the diverse genomes' species clusters. See docs/pipeline/premise.md.
workflow CONTROLS {
    take:
    gate_fasta
    panel_table
    control_taxa

    main:
    diverse = manifestSpec(params.controls_diverse_spec)
    clonal = manifestSpec(params.controls_clonal_spec)
    accession = params.controls_clonal_accession
    replicates = params.controls_clonal_replicates
    anchor = params.alleles_anchor == null ? params.loci_anchor : params.alleles_anchor

    SIMULATE_DIVERSE(announceStart(channel.of(diverse), 'Control reads'), specLock(diverse), '',
                     params.controls_reads, params.controls_seed, '', 1)
    SIMULATE_CLONAL(channel.of(clonal), specLock(clonal), '', params.controls_reads,
                    params.controls_seed, accession, replicates)

    // A pseudo-sample is named by the genome's accession, or `clonal-<ii>` for a replicate
    // of the clonal genome; neither can be a sequencing run's name.
    simulated = SIMULATE_DIVERSE.out.reads.flatten().mix(SIMULATE_CLONAL.out.reads.flatten())
        .map { file ->
            def name = file.name.replace('.fastq.gz', '')
            name = name.substring(0, name.lastIndexOf('@'))
            if (name == accession) {
                name = 'clonal-01'
            }
            else if (name.startsWith("${accession}-")) {
                name = 'clonal-' + name.substring(accession.length() + 1)
            }
            tuple(name, file)
        }
    CONTROL_GATE(simulated, gate_fasta.first(), params.filter_k, params.filter_hdist)
    gated = CONTROL_GATE.out.reads.map { file ->
        tuple(file.name.replace('.loci.fastq.gz', ''), file)
    }
    CONTROL_ALLELES(gated, panel_table.first(), anchor, params.alleles_mismatches,
                    params.alleles_max_read_length, false)
    CONTROL_TABLE(CONTROL_ALLELES.out.alleles.collect(), CONTROL_ALLELES.out.stats.collect(),
                  params.controls_alleles_table, params.controls_stats_table)

    def clonal_names = (1..replicates).collect { i -> String.format('clonal-%02d', i) }.join(' ')
    CONTROL_GROUPS(control_taxa, clonal_names, params.controls_groups_table)

    emit:
    alleles = CONTROL_TABLE.out.alleles
    groups = CONTROL_GROUPS.out.groups
    tables = announceDone(CONTROL_TABLE.out.alleles.mix(CONTROL_TABLE.out.stats,
                                                        CONTROL_GROUPS.out.groups),
                          'Controls')
}

// The sample table and the stutter profile, which the spike-ins and the entropy stage both
// read. The sample table comes from the body-site, Salter and (if set) clone lockfiles and
// the derived run tables, so it covers samples that have no alleles yet. The profile is
// measured on S. bongori in the Salter high-template runs of the hosts' allele table.
workflow STUTTER_PROFILE {
    take:
    alleles
    panel_table
    filter_summary

    main:
    derived = "${projectDir}/../data/derived"
    salter_spec = manifestSpec(params.samples_salter_spec)
    clone_spec = params.samples_clone_spec ? manifestSpec(params.samples_clone_spec) : null
    SAMPLE_TABLE(files(params.hmp_sample_locks, checkIfExists: true),
                 file("${derived}/${params.hmp_sra_runs_table}", checkIfExists: true),
                 file("${salter_spec.parent}/${salter_spec.simpleName}.lock.json",
                      checkIfExists: true),
                 file("${derived}/${params.salter_runs_table}", checkIfExists: true),
                 clone_spec ? file("${clone_spec.parent}/${clone_spec.simpleName}.lock.json",
                                   checkIfExists: true) : [],
                 clone_spec ? file("${derived}/${params.clone_runs_table}",
                                   checkIfExists: true) : [])

    STUTTER(alleles.first(), panel_table.first(), SAMPLE_TABLE.out.samples,
            filter_summary.first(), params.entropy_min_reads,
            params.entropy_stutter_min_locus_samples, params.entropy_seed)

    emit:
    samples = SAMPLE_TABLE.out.samples
    profile = STUTTER.out.profile
}

// The entropy stage: every locus's entropy per cohort and the H1 and H2 tests with the
// sensitivity grid, with the stutter profile as the within-sample null. The thresholds are
// the pre-registered `entropy_*` params. Run on its own, the alleles, the spike mixes, the
// panel and the filter summary are the ones earlier runs published. See
// docs/pipeline/entropy.md.
workflow ENTROPY_STAGE {
    take:
    alleles
    spiked
    labels
    panel_table
    filter_summary
    samples
    profile

    main:
    derived = "${projectDir}/../data/derived"
    ENTROPY(alleles.first(), spiked.first(), labels.first(), panel_table.first(),
            samples, filter_summary.first(),
            params.entropy_min_reads, params.entropy_min_samples, params.entropy_n_match,
            params.entropy_n_rep, params.entropy_n_perm, params.entropy_seed)

    HYPOTHESES(alleles.first(), spiked.first(), labels.first(), panel_table.first(),
               samples, filter_summary.first(),
               file("${derived}/${params.salter_concentration_table}", checkIfExists: true),
               ENTROPY.out.locus, profile,
               params.entropy_min_reads, params.entropy_min_samples, params.entropy_n_match,
               params.entropy_n_rep, params.entropy_n_perm, params.entropy_thin_fractions,
               params.entropy_sensitivity_min_reads, params.entropy_sensitivity_min_samples,
               params.entropy_seed)

    emit:
    locus = ENTROPY.out.locus
    sample = ENTROPY.out.sample
    tables = ENTROPY.out.locus.mix(ENTROPY.out.sample, ENTROPY.out.depth_match)
    tests = announceDone(HYPOTHESES.out.h1.mix(HYPOTHESES.out.h2, HYPOTHESES.out.h2_pcoa,
                                              HYPOTHESES.out.sensitivity),
                         'Entropy')
}

// The premise gate (G2): per species and body site, the HMP samples' discordance from the
// leave-one-out consensus against the clonal Salter runs, and the verdict. The thresholds are
// the pre-registered `premise_*` params. Run on its own, the alleles, the panel, the genome
// taxa and the sample table are the ones earlier runs published. The method controls'
// pseudo-sample alleles are optional files (`premise_control_alleles`,
// `premise_control_groups`), or the tables of the controls part when it runs in the same
// invocation; without either the verdict is pending. See docs/pipeline/premise.md.
workflow PREMISE_STAGE {
    take:
    alleles
    panel_table
    taxa
    samples
    control_alleles
    control_groups

    main:
    PREMISE(alleles.first(), panel_table.first(), taxa.first(), samples.first(),
            control_alleles, control_groups,
            params.premise_l, params.premise_r, params.premise_min_samples,
            params.premise_n_perm, params.premise_n_boot, params.premise_seed,
            params.premise_alpha, params.premise_min_cohorts, params.premise_pass_share)

    emit:
    tables = announceDone(PREMISE.out.samples.mix(PREMISE.out.cohorts, PREMISE.out.gate),
                          'Premise')
}

// The classify stage: the features built from the entropy tables, the classifier trained on
// them and tested on Gihawi's labels, and the Salter dilution series run through decontam
// as the baseline the classifier is compared against. Run on its own, the entropy tables,
// the spike labels, the alleles and the panel are the ones earlier runs published; the
// Salter concentrations and Gihawi's labels are committed tables. See docs/pipeline/classify.md.
workflow CLASSIFY_STAGE {
    take:
    locus
    sample
    profile
    samples
    labels
    alleles
    panel_table

    main:
    derived = "${projectDir}/../data/derived"
    CLASSIFY_FEATURES(locus.first(), sample.first(), profile.first(), panel_table.first(),
                      samples.first(), labels.first(),
                      params.classify_n_sim, params.classify_seed)

    CLASSIFY_TRAIN(CLASSIFY_FEATURES.out.features,
                   file("${derived}/${params.gihawi_labels_table}", checkIfExists: true),
                   params.classify_min_rows_per_class, params.classify_min_genera_per_class,
                   params.classify_n_boot, params.classify_loci, params.classify_seed)

    SALTER_ABUNDANCE(alleles.first(), panel_table.first(), samples.first(),
                     file("${derived}/${params.salter_concentration_table}",
                          checkIfExists: true))

    // The script is staged as an input: the image carries no repository source.
    DECONTAM(file("${projectDir}/../src/R/decontam/frequency.R", checkIfExists: true),
             SALTER_ABUNDANCE.out.abundance, SALTER_ABUNDANCE.out.concentration,
             params.classify_decontam_threshold)

    BASELINE_COMPARE(DECONTAM.out.calls, CLASSIFY_TRAIN.out.genus_calls, panel_table.first())

    emit:
    tables = CLASSIFY_FEATURES.out.features
        .mix(CLASSIFY_TRAIN.out.cv, CLASSIFY_TRAIN.out.scores, CLASSIFY_TRAIN.out.shap,
             CLASSIFY_TRAIN.out.shap_summary, CLASSIFY_TRAIN.out.genus_calls,
             CLASSIFY_TRAIN.out.ablation, CLASSIFY_TRAIN.out.transfer)
    baseline = SALTER_ABUNDANCE.out.abundance
        .mix(SALTER_ABUNDANCE.out.concentration, DECONTAM.out.calls,
             announceDone(BASELINE_COMPARE.out.baseline, 'Classify'))
}

// The method controls' tables for the premise part: the files `premise_control_alleles` and
// `premise_control_groups` name, as a pair, or none.
def premiseControlFiles() {
    def has_alleles = params.premise_control_alleles ? true : false
    def has_groups = params.premise_control_groups ? true : false
    if (has_alleles != has_groups) {
        error('--premise_control_alleles and --premise_control_groups go together')
    }
    return has_alleles
        ? [channel.value(file(params.premise_control_alleles, checkIfExists: true)),
           channel.value(file(params.premise_control_groups, checkIfExists: true))]
        : [channel.value([]), channel.value([])]
}

// What a run of `--pipeline` asks for: each part named, `all` meaning every one, and the
// parts that did not run left for the published outputs of an earlier run to stand in.
def pipelineParts(selection) {
    def known = ['catalog', 'filter', 'alleles', 'spike', 'entropy', 'controls', 'premise', 'classify']
    def named = selection.toString().tokenize(',').collect { part -> part.trim() }
    def unknown = named.findAll { part -> part != 'all' && !(part in known) }
    if (unknown || !named) {
        error("unknown --pipeline '${selection}'; use 'all' or a comma-separated list of " +
              known.join(', '))
    }
    return named.contains('all') ? known : named
}

// A published output of an earlier run, for a part that starts without the part that makes it.
def published(path) {
    return channel.value(file("${workflow.outputDir}/${path}", checkIfExists: true))
}

workflow {
    main:
    notifyRun()

    derived = channel.empty()
    catalog = channel.empty()
    beds = channel.empty()
    sweep = channel.empty()
    panel_catalogs = channel.empty()
    panel_beds = channel.empty()
    loci = channel.empty()
    screens = channel.empty()
    genotypes = channel.empty()
    panel = channel.empty()
    reads = channel.empty()
    counts = channel.empty()
    summary = channel.empty()
    alleles = channel.empty()
    allele_stats = channel.empty()
    spike_check = channel.empty()
    spike_mixed = channel.empty()
    spike_tables = channel.empty()
    entropy_tables = channel.empty()
    entropy_tests = channel.empty()
    premise_tables = channel.empty()
    control_tables = channel.empty()
    classify_tables = channel.empty()
    classify_baseline = channel.empty()
    if (params.stage == 'preprocess') {
        if (!(params.preprocess in ['all', 'tables', 'catalog', 'sweep'])) {
            error("unknown --preprocess '${params.preprocess}'; " +
                  "use 'all', 'tables', 'catalog' or 'sweep'")
        }
        out = PREPROCESS()
        derived = out.tables
        catalog = out.catalog
        beds = out.beds
        sweep = out.sweep
    }
    else if (params.stage == 'pipeline') {
        def parts = pipelineParts(params.pipeline)
        // The panel the gate and the caller read. A part that starts after the catalog
        // reads what an earlier catalog run published.
        gate_fasta = channel.empty()
        panel_table = channel.empty()
        taxa = channel.empty()
        control_taxa = channel.empty()
        if ('catalog' in parts) {
            built = CATALOG()
            panel_catalogs = built.catalogs
            panel_beds = built.beds
            loci = built.loci
            screens = built.screens
            genotypes = built.genotypes
            panel = built.panel
            gate_fasta = built.gate_fasta
            panel_table = built.panel_table
            taxa = built.taxa
            control_taxa = built.control_taxa
        }
        else {
            if ('filter' in parts || 'spike' in parts || 'controls' in parts) {
                gate_fasta = published('catalog/tr-gate.fa')
            }
            if ('alleles' in parts || 'spike' in parts || 'entropy' in parts ||
                    'controls' in parts || 'premise' in parts || 'classify' in parts) {
                panel_table = published('catalog/tr-panel.tsv')
            }
            if ('spike' in parts || 'premise' in parts) {
                taxa = published('catalog/genome-taxa.tsv')
            }
            if ('controls' in parts) {
                control_taxa = published('catalog/control-taxa.tsv')
            }
        }
        gated = channel.empty()
        if ('filter' in parts) {
            filtered = FILTER(gate_fasta)
            gated = filtered.reads
            reads = filtered.reads
            counts = filtered.counts
            summary = filtered.summary
        }
        else if ('alleles' in parts) {
            gated = channel.fromPath("${workflow.outputDir}/filter/reads/*.loci.fastq.gz",
                                     checkIfExists: true)
        }
        host_alleles = channel.empty()
        if ('alleles' in parts) {
            called = ALLELES(gated, panel_table)
            alleles = called.alleles
            allele_stats = called.stats
            host_alleles = called.alleles
        }
        else if ('spike' in parts || 'entropy' in parts || 'premise' in parts ||
                     'classify' in parts) {
            host_alleles = published('alleles/alleles.tsv')
        }
        filter_summary = channel.empty()
        if ('spike' in parts || 'entropy' in parts) {
            filter_summary = ('filter' in parts) ? summary : published('filter/filter-summary.tsv')
        }
        // The sample table and the stutter profile come before the spike-ins, which draw
        // their stutter from the profile, and the entropy stage, which uses it as the null.
        entropy_profile = channel.empty()
        entropy_samples = channel.empty()
        if ('spike' in parts || 'entropy' in parts) {
            profiled = STUTTER_PROFILE(host_alleles, panel_table, filter_summary)
            entropy_profile = profiled.profile
            entropy_samples = profiled.samples
            entropy_tables = profiled.samples.mix(profiled.profile)
        }
        else if ('classify' in parts) {
            entropy_profile = published('entropy/stutter-profile.tsv')
            entropy_samples = published('entropy/samples.tsv')
        }
        else if ('premise' in parts) {
            entropy_samples = published('entropy/samples.tsv')
        }
        spike_alleles = channel.empty()
        spike_labels = channel.empty()
        if ('spike' in parts) {
            spiked = SPIKE(gate_fasta, panel_table, host_alleles, taxa, entropy_profile)
            spike_check = spiked.check
            spike_mixed = spiked.mixed
            spike_tables = spiked.tables
            spike_alleles = spiked.mixed_alleles
            spike_labels = spiked.mixed_labels
        }
        else if ('entropy' in parts) {
            spike_alleles = published('spike/alleles-spiked.tsv')
            spike_labels = published('spike/spike-labels.tsv')
        }
        entropy_locus = channel.empty()
        entropy_sample = channel.empty()
        if ('entropy' in parts) {
            measured = ENTROPY_STAGE(host_alleles, spike_alleles, spike_labels, panel_table,
                                     filter_summary, entropy_samples, entropy_profile)
            entropy_tables = entropy_tables.mix(measured.tables)
            entropy_tests = measured.tests
            entropy_locus = measured.locus
            entropy_sample = measured.sample
        }
        else if ('classify' in parts) {
            entropy_locus = published('entropy/locus-entropy.tsv')
            entropy_sample = published('entropy/sample-locus-entropy.tsv')
        }
        controls = null
        if ('controls' in parts) {
            controls = CONTROLS(gate_fasta, panel_table, control_taxa)
            control_tables = controls.tables
        }
        if ('premise' in parts) {
            // The controls this invocation made, else the files the params name.
            if (controls != null && (params.premise_control_alleles || params.premise_control_groups)) {
                error('the controls part makes the premise controls; do not also set ' +
                      '--premise_control_alleles or --premise_control_groups')
            }
            def method_controls = controls != null
                ? [controls.alleles.first(), controls.groups.first()]
                : premiseControlFiles()
            premise_tables = PREMISE_STAGE(host_alleles, panel_table, taxa, entropy_samples,
                                           method_controls[0], method_controls[1]).tables
        }
        if ('classify' in parts) {
            if (!('spike' in parts) && !('entropy' in parts)) {
                spike_labels = published('spike/spike-labels.tsv')
            }
            classified = CLASSIFY_STAGE(entropy_locus, entropy_sample, entropy_profile,
                                        entropy_samples, spike_labels, host_alleles, panel_table)
            classify_tables = classified.tables
            classify_baseline = classified.baseline
        }
    }
    else {
        error("unknown --stage '${params.stage}'; use 'preprocess' or 'pipeline'")
    }

    publish:
    derived = derived
    catalog = catalog
    beds = beds
    sweep = sweep
    panel_catalogs = panel_catalogs
    panel_beds = panel_beds
    loci = loci
    screens = screens
    genotypes = genotypes
    panel = panel
    reads = reads
    counts = counts
    summary = summary
    alleles = alleles
    allele_stats = allele_stats
    spike_check = spike_check
    spike_mixed = spike_mixed
    spike_tables = spike_tables
    entropy_tables = entropy_tables
    entropy_tests = entropy_tests
    premise_tables = premise_tables
    control_tables = control_tables
    classify_tables = classify_tables
    classify_baseline = classify_baseline
}

output {
    // The derived tables are committed, so they are published into the working tree, not
    // into results/. docs/data/README.md says what each one is.
    derived {
        path 'derived'
    }
    // The catalog is not committed: its parameters are not settled, so what lands here is
    // one point in a sweep rather than a result. /data/derived/catalog/ is git-ignored for
    // that reason, and the path encodes the parameters it was built with.
    catalog {
        path 'derived/catalog'
    }
    beds {
        path 'derived/catalog'
    }
    sweep {
        path 'derived/catalog'
    }
    // The pipeline stage publishes into results/. Everything is copied, not symlinked: a
    // symlink into work/ is destroyed by `nextflow clean`, which is fine for a table that
    // rebuilds in minutes and not for reads that took a day to stream.
    // The reference catalog, kept together so the reads can always be traced to the loci
    // they were gated against: each spec's calls, the merged loci and what dropped, the
    // screens, and the panel the gate reads.
    panel_catalogs {
        path 'catalog'
        mode 'copy'
    }
    panel_beds {
        path 'catalog'
        mode 'copy'
    }
    loci {
        path 'catalog'
        mode 'copy'
    }
    screens {
        path 'catalog'
        mode 'copy'
    }
    genotypes {
        path 'catalog'
        mode 'copy'
    }
    panel {
        path 'catalog'
        mode 'copy'
    }
    reads {
        path 'filter/reads'
        mode 'copy'
    }
    counts {
        path 'filter/counts'
        mode 'copy'
    }
    summary {
        path 'filter'
        mode 'copy'
    }
    // Allele calls per sample, and what the caller made of each sample's reads.
    alleles {
        path 'alleles'
        mode 'copy'
    }
    allele_stats {
        path 'alleles'
        mode 'copy'
    }
    // The spike-in benchmark: the caller's score against known lengths, the simulated
    // genomes' own alleles, and those mixed into the hosts with their labels.
    spike_check {
        path 'spike'
        mode 'copy'
    }
    spike_mixed {
        path 'spike'
        mode 'copy'
    }
    spike_tables {
        path 'spike'
        mode 'copy'
    }
    // The entropy tables, the stutter profile, and the hypothesis tests that read them.
    entropy_tables {
        path 'entropy'
        mode 'copy'
    }
    entropy_tests {
        path 'entropy'
        mode 'copy'
    }
    // The premise gate's method controls: the pseudo-samples' alleles and their groups.
    control_tables {
        path 'controls'
        mode 'copy'
    }
    // The premise gate's per-sample and per-cohort tables and its verdict.
    premise_tables {
        path 'premise'
        mode 'copy'
    }
    // The classifier's features, cross-validation, scores, attributions, genus calls and
    // transfer test, and the decontam baseline it is compared against.
    classify_tables {
        path 'classify'
        mode 'copy'
    }
    classify_baseline {
        path 'classify'
        mode 'copy'
    }
}
