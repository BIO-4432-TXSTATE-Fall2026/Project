

```mermaid
flowchart TD
    subgraph ACQ["1. Data acquisition"]
        HMP["HMP1 shotgun reads<br/>274 samples, 1.77 TB"]
        SALT["Salter 2014 dilution series<br/>35 runs, 4 extraction kits"]
        META["SRA metadata freeze"]
        REFG["HMP reference genomes<br/>198, target genera"]
        MOCK["Mock community<br/>22 known strains"]
        CONTG["Contaminant genomes<br/>5 kit genera"]
        CHM13["T2T-CHM13<br/>human reference"]
        GIHAWI["Gihawi 2023 audit<br/>taxa rejected as misclassified"]
    end

    subgraph CATALOG["2. Reference cataloging"]
        FIND["TR finder over reference contigs<br/>(inTRuder fork)"]
        MERGE["Merge calls into loci<br/>canonical motif + anchors"]
        CAT["TR locus catalog"]
        SELFCHK{{"Mock screen:<br/>annotate loci that recover<br/>in the mock strains"}}
        HUMSCR{{"Human screen:<br/>does the locus sequence<br/>match CHM13?"}}
    end

    subgraph MEASURE["3. Allele calling"]
        GATE["Search sequences<br/>catalog loci and their flanks"]
        STREAM["Keep only reads that<br/>match a catalog locus"]
        ANCHOR["Assign each kept read to its locus"]
        ALLELE["Per-sample allele lengths"]
        SPIKE["Known contaminant reads<br/>mixed into HMP samples"]
    end

    subgraph STATS["4. Entropy and the hypotheses"]
        ENT["Cross-sample allele-length entropy per locus<br/>depth as a covariate"]
        GENUINE["Entropy of real microbes<br/>HMP body sites"]
        CLONAL["Entropy of kit contaminants<br/>Salter kits"]
        H1{{"H1: Is there an entropy gap,<br/>and does it hold as<br/>read depth falls?"}}
        H2{{"H2: Do contaminants cluster<br/>by kit/batch while genuine<br/>taxa do not?"}}
    end

    subgraph OUTPUT["5. Classification and validation"]
        FEAT["TR diversity + batch features"]
        MODEL["Gradient boosting + SHAP<br/>(isolation forest fallback)"]
        BASE["Baseline: decontam<br/>on the Salter dilution series"]
        TRANSFER["Test: do we flag<br/>the taxa the audit rejected?"]
        DELIV(["Hopeful output:<br/>control-free contaminant detection<br/>flags kit contaminants<br/>in existing datasets"])
    end

    REFG --> FIND
    MOCK --> FIND
    CONTG --> FIND
    FIND --> MERGE --> CAT
    MOCK --> SELFCHK
    CAT --> SELFCHK
    CHM13 --> HUMSCR
    CAT --> HUMSCR
    SELFCHK -->|"annotated with mock recovery"| GATE
    HUMSCR -->|"loci with no human match"| GATE

    HMP --> STREAM
    SALT --> STREAM
    CONTG --> SPIKE
    SPIKE --> STREAM
    GATE --> STREAM
    STREAM --> ANCHOR --> ALLELE

    ALLELE --> ENT
    ENT --> GENUINE
    ENT --> CLONAL
    GENUINE --> H1
    CLONAL --> H1
    META --> H2
    ENT --> H2

    H1 --> FEAT
    H2 --> FEAT
    FEAT --> MODEL
    SPIKE -.->|"training labels"| MODEL
    MODEL --> DELIV
    BASE --> DELIV
    GIHAWI --> TRANSFER
    MODEL --> TRANSFER
    TRANSFER --> DELIV

    classDef genuine fill:#cfe6f7,stroke:#30566e,color:#10242f
    classDef contaminant fill:#e8dfc0,stroke:#7a6a35,color:#2b2512
    classDef reference fill:#ded0ec,stroke:#5e4878,color:#241a30
    class HMP,GENUINE genuine
    class SALT,CONTG,SPIKE,CLONAL,GIHAWI contaminant
    class REFG,MOCK,CHM13,FIND,MERGE,CAT,SELFCHK,HUMSCR,GATE reference
```

A rendered copy of the same diagram is in `docs/documents/flowchart.png`, for viewers that
do not draw Mermaid. Rebuild it after editing the block above:

```sh
docs/documents/render-flowchart.sh docs/documents/flowchart.md docs/documents/flowchart.png 2
```

The script drives the local Chrome in headless mode: it renders the Mermaid block with
the ELK layout engine, lifts the lane titles clear of the edges, gives each edge a white
halo so crossings read as jumps, and screenshots the result at the trailing scale factor.
It needs Google Chrome installed and network access for the Mermaid module, so it is a
macOS helper rather than a Pixi task. GitHub draws the block above with its own layout
engine, so the page and the PNG route their edges differently.