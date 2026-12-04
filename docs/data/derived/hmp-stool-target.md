# `hmp-stool-target.tsv`

The genome list behind the spec `reference/hmp-stool-target`: HMP reference
genomes of ten abundant stool genera, from which the catalog builds TR loci for the
stool within- versus between-subject test. It parallels
[`reference/hmp-target`](../../manifests/reference/hmp-target.md), which covers only oral
genera. The user approved the ten genera on 2026-12-03, and the spec was made with the
command below (see [`hmp-stool-target.md`](../../manifests/reference/hmp-stool-target.md)).

Rebuild the table, never by hand. `list.json` is a copy of the bucket's
`reference_genomes/list.json` (see [`hmp-list.md`](../../manifests/reference/hmp-list.md)):

```sh
pixi run python scripts/select_hmp_stool_target.py --list list.json --print-command
```

The script reads `manifests/hmp/bucket.lock.json` and the bucket, and writes only the table.

## Shape

146 genomes, 641 MB, one file each, columns `genome_dir, organism, genus, species,
body_site, file, format, size_bytes, reason`, sorted by genus then directory. `species` is
the name-based species of `hmp_project taxa`; the catalog's polymorphism filter uses the
95% ANI cluster instead, which only the cluster run can give.

| Genus            | Genomes | MB  | Species with the most genomes                           |
| ---------------- | ------- | --- | ------------------------------------------------------- |
| Bacteroides      | 70      | 394 | B. fragilis (10), B. ovatus (6), B. dorei (5), 22 `sp.` |
| Bifidobacterium  | 22      | 54  | B. longum (10), B. dentium (3)                          |
| Eubacterium      | 15      | 40  | E. siraeum (3), E. rectale (2)                          |
| Ruminococcus     | 10      | 32  | R. obeum (2), R. torques (2)                            |
| Parabacteroides  | 9       | 46  | P. merdae (3), P. johnsonii (2), P. distasonis (2)      |
| Faecalibacterium | 5       | 16  | F. prausnitzii (4)                                      |
| Alistipes        | 4       | 13  | one each of four species                                |
| Roseburia        | 4       | 17  | R. intestinalis (3)                                     |
| Coprococcus      | 4       | 18  | one each of four species                                |
| Dorea            | 3       | 10  | D. formicigenerans (2)                                  |

Selection is by genus, not body site: 107 genomes are `Gastrointestinal_tract`, 32 are `z`
(unassigned), 4 are `Oral` (*Eubacterium saphenum* `33149`, *yurii* `50511`, *infirmum*
`52085` and *Eubacterium* sp. AS15 `78563`) and 3 are `Urogenital_tract` (bifidobacteria).

## Why these genera

Abundance and prevalence in healthy-adult stool: Bacteroidetes (*Bacteroides*,
*Parabacteroides*, *Alistipes*) and Clostridia (*Faecalibacterium*, *Roseburia*,
*Eubacterium*, *Ruminococcus*, *Coprococcus*, *Dorea*) dominate HMP stool, with
*Bifidobacterium* the main Actinobacteria genus (Human Microbiome Project Consortium, 2012,
*Nature* 486:207; Lloyd-Price et al., 2017, *Nature* 550:61). Candidates were ranked by
their HMP genomes, the cost proxy (`hmp-target` is 198 genomes, 470 MB):

- Already covered: *Prevotella* (*Segatella*). *Bacteroides* includes the 2013 names
  *B. vulgatus* and *B. dorei*, now *Phocaeicola*.
- Too few genomes: *Odoribacter* 1, *Blautia* 2, *Anaerostipes* 2, *Collinsella* 4,
  *Subdoligranulum* 2, *Sutterella* 3. *Akkermansia* has no HMP genome.
- Not genera: `Lachnospiraceae bacterium` (16 genomes), `Erysipelotrichaceae bacterium` (5)
  and `Coprobacillus` (5) are family-level or unplaced names.
- Not abundant in healthy stool: *Escherichia* (34 genomes, 139 MB, *E. coli* 31),
  *Enterococcus* (109, 330 MB), *Clostridium* (33, 136 MB, polyphyletic) and *Lactobacillus*
  (70, mostly vaginal). *Escherichia* is the cheapest add-on for per-species depth: it is
  the only candidate with a species far above `panel_min_genomes`.

By name, only *B. fragilis* and *B. longum* reach `panel_min_genomes` (10). The ANI
clusters may add to these (*Bacteroides* `sp.` strains joining a named species) or merge
named species (*B. dorei* with *B. vulgatus*, *B. ovatus* with *B. xylanisolvens*). Other
species stay `ineligible`, which analyses still select (`docs/pipeline/catalog.md`).

## Selection rules

As for `hmp-target`:

- The organism is `list.json`'s. The 8 directories it lacks (`158721`, `169453` to
  `169456`, `169467`, `169468`, `170040`) are read from their GenBank `ORGANISM` line;
  none is in these genera. `science_paper/` is not a genome directory and is skipped.
- Contig `.nuc.fsa` where the genome has one (121, with the scaffold FASTA excluded in 100
  of them); the one `.nuc.fsa` of a finished genome with no contig assembly (24, reason
  `only fasta`); `.nuc.gbk` where the directory has no FASTA (`18187`, *C. eutactus*,
  reason `contig genbank; no fasta`).
- Every file is in `hmp/bucket` with a non-zero size and answers a one-byte read. None of
  these genera hit an empty or access-denied file.

## The spec command

One `--include` per genome directory and one `--exclude` per scaffold FASTA. It makes
`manifests/reference/hmp-stool-target.json` and is run only after the genus set is
approved. Every `hmp` spec gets role `target` (`cli/taxa.py:spec_role`); the spec is then
added to `panel_specs`.

```sh
pixi run new reference/hmp-stool-target --dataset=hmp --prefix=reference_genomes \
  --include='18147/*.nuc.fsa' \
  --include='18153/*.nuc.fsa' \
  --include='18155/*.nuc.fsa' \
  --include='18157/*.nuc.fsa' \
  --include='18159/*.nuc.fsa' \
  --include='18163/*.nuc.fsa' \
  --include='18177/*.nuc.fsa' \
  --include='18179/*.nuc.fsa' \
  --include='18187/*.nuc.gbk' \
  --include='18191/*.nuc.fsa' \
  --include='18193/*.nuc.fsa' \
  --include='18195/*.nuc.fsa' \
  --include='18197/*.nuc.fsa' \
  --include='18199/*.nuc.fsa' \
  --include='18203/*.nuc.fsa' \
  --include='18921/*.nuc.fsa' \
  --include='18927/*.nuc.fsa' \
  --include='19655/*.nuc.fsa' \
  --include='19859/*.nuc.fsa' \
  --include='20521/*.nuc.fsa' \
  --include='20523/*.nuc.fsa' \
  --include='20525/*.nuc.fsa' \
  --include='20555/*.nuc.fsa' \
  --include='20557/*.nuc.fsa' \
  --include='27823/*.nuc.fsa' \
  --include='27825/*.nuc.fsa' \
  --include='27827/*.nuc.fsa' \
  --include='27829/*.nuc.fsa' \
  --include='27831/*.nuc.fsa' \
  --include='29259/*.nuc.fsa' \
  --include='29261/*.nuc.fsa' \
  --include='29269/*.nuc.fsa' \
  --include='30005/*.nuc.fsa' \
  --include='30007/*.nuc.fsa' \
  --include='30027/*.nuc.fsa' \
  --include='30055/*.nuc.fsa' \
  --include='30065/*.nuc.fsa' \
  --include='30371/*.nuc.fsa' \
  --include='30373/*.nuc.fsa' \
  --include='30749/*.nuc.fsa' \
  --include='30751/*.nuc.fsa' \
  --include='30757/*.nuc.fsa' \
  --include='31395/*.nuc.fsa' \
  --include='31437/*.nuc.fsa' \
  --include='32047/*.nuc.fsa' \
  --include='32049/*.nuc.fsa' \
  --include='32051/*.nuc.fsa' \
  --include='32433/*.nuc.fsa' \
  --include='32435/*.nuc.fsa' \
  --include='32437/*.nuc.fsa' \
  --include='32439/*.nuc.fsa' \
  --include='32441/*.nuc.fsa' \
  --include='32443/*.nuc.fsa' \
  --include='32445/*.nuc.fsa' \
  --include='32447/*.nuc.fsa' \
  --include='32449/*.nuc.fsa' \
  --include='32451/*.nuc.fsa' \
  --include='32503/*.nuc.fsa' \
  --include='33149/*.nuc.fsa' \
  --include='38347/*.nuc.fsa' \
  --include='38349/*.nuc.fsa' \
  --include='38351/*.nuc.fsa' \
  --include='38353/*.nuc.fsa' \
  --include='38355/*.nuc.fsa' \
  --include='38359/*.nuc.fsa' \
  --include='38765/*.nuc.fsa' \
  --include='38767/*.nuc.fsa' \
  --include='38771/*.nuc.fsa' \
  --include='38773/*.nuc.fsa' \
  --include='39149/*.nuc.fsa' \
  --include='39151/*.nuc.fsa' \
  --include='39153/*.nuc.fsa' \
  --include='39157/*.nuc.fsa' \
  --include='39159/*.nuc.fsa' \
  --include='39161/*.nuc.fsa' \
  --include='39165/*.nuc.fsa' \
  --include='39167/*.nuc.fsa' \
  --include='39169/*.nuc.fsa' \
  --include='39177/*.nuc.fsa' \
  --include='39179/*.nuc.fsa' \
  --include='39357/*.nuc.fsa' \
  --include='39375/*.nuc.fsa' \
  --include='40009/*.nuc.fsa' \
  --include='40011/*.nuc.fsa' \
  --include='40013/*.nuc.fsa' \
  --include='41951/*.nuc.fsa' \
  --include='41953/*.nuc.fsa' \
  --include='41955/*.nuc.fsa' \
  --include='41959/*.nuc.fsa' \
  --include='42763/*.nuc.fsa' \
  --include='42769/*.nuc.fsa' \
  --include='42771/*.nuc.fsa' \
  --include='42773/*.nuc.fsa' \
  --include='45861/*.nuc.fsa' \
  --include='45913/*.nuc.fsa' \
  --include='45915/*.nuc.fsa' \
  --include='45917/*.nuc.fsa' \
  --include='45919/*.nuc.fsa' \
  --include='45953/*.nuc.fsa' \
  --include='45961/*.nuc.fsa' \
  --include='45963/*.nuc.fsa' \
  --include='46373/*.nuc.fsa' \
  --include='46377/*.nuc.fsa' \
  --include='46407/*.nuc.fsa' \
  --include='46809/*.nuc.fsa' \
  --include='48509/*.nuc.fsa' \
  --include='48511/*.nuc.fsa' \
  --include='50511/*.nuc.fsa' \
  --include='51077/*.nuc.fsa' \
  --include='51373/*.nuc.fsa' \
  --include='52085/*.nuc.fsa' \
  --include='54031/*.nuc.fsa' \
  --include='64801/*.nuc.fsa' \
  --include='64803/*.nuc.fsa' \
  --include='64805/*.nuc.fsa' \
  --include='64807/*.nuc.fsa' \
  --include='64809/*.nuc.fsa' \
  --include='64811/*.nuc.fsa' \
  --include='64813/*.nuc.fsa' \
  --include='64815/*.nuc.fsa' \
  --include='64817/*.nuc.fsa' \
  --include='64819/*.nuc.fsa' \
  --include='64821/*.nuc.fsa' \
  --include='64823/*.nuc.fsa' \
  --include='64825/*.nuc.fsa' \
  --include='64827/*.nuc.fsa' \
  --include='64829/*.nuc.fsa' \
  --include='64831/*.nuc.fsa' \
  --include='64833/*.nuc.fsa' \
  --include='64835/*.nuc.fsa' \
  --include='64837/*.nuc.fsa' \
  --include='64839/*.nuc.fsa' \
  --include='64883/*.nuc.fsa' \
  --include='64885/*.nuc.fsa' \
  --include='64887/*.nuc.fsa' \
  --include='64889/*.nuc.fsa' \
  --include='64891/*.nuc.fsa' \
  --include='64893/*.nuc.fsa' \
  --include='71525/*.nuc.fsa' \
  --include='71527/*.nuc.fsa' \
  --include='71529/*.nuc.fsa' \
  --include='78563/*.nuc.fsa' \
  --include='89645/*.nuc.fsa' \
  --include='89647/*.nuc.fsa' \
  --include='89649/*.nuc.fsa' \
  --include='89651/*.nuc.fsa' \
  --exclude='18147/18147.DS264289-DS264342.nuc.fsa' \
  --exclude='18153/18153.DS264343-DS264383.nuc.fsa' \
  --exclude='18157/18157.DS264384-DS264419.nuc.fsa' \
  --exclude='18159/18159.DS264262-DS264288.nuc.fsa' \
  --exclude='18191/18191.DS264553-DS264584.nuc.fsa' \
  --exclude='18193/18193.DS264460-DS264552.nuc.fsa' \
  --exclude='18195/18195.DS362217-DS362249.nuc.fsa' \
  --exclude='18197/18197.DS264420-DS264459.nuc.fsa' \
  --exclude='18199/18199.GG697149-GG697168.nuc.fsa' \
  --exclude='18203/18203.DS483479-DS483503.nuc.fsa' \
  --exclude='18921/18921.DS499508-DS499551.nuc.fsa' \
  --exclude='18927/18927.DS483460-DS483478.nuc.fsa' \
  --exclude='19655/19655.DS499570-DS499581.nuc.fsa' \
  --exclude='19859/19859.DS499661-DS499677.nuc.fsa' \
  --exclude='20521/20521.DS981427-DS981516.nuc.fsa' \
  --exclude='20525/20525.GG662005-GG662017.nuc.fsa' \
  --exclude='20557/20557.DS990163-DS990209.nuc.fsa' \
  --exclude='27823/27823.GG688317-GG688349.nuc.fsa' \
  --exclude='27825/27825.DS996920-DS996928.nuc.fsa' \
  --exclude='27827/27827.DS995508-DS995527.nuc.fsa' \
  --exclude='27829/27829.DS990117-DS990135.nuc.fsa' \
  --exclude='27831/27831.DS995528-DS995567.nuc.fsa' \
  --exclude='29259/29259.GG729830-GG729932.nuc.fsa' \
  --exclude='29261/29261.GG663535-GG663540.nuc.fsa' \
  --exclude='29269/29269.DS996836-DS996879.nuc.fsa' \
  --exclude='30005/30005.GG692713-GG692814.nuc.fsa' \
  --exclude='30007/30007.DS996440-DS996545.nuc.fsa' \
  --exclude='30027/30027.EQ973486-EQ973551.nuc.fsa' \
  --exclude='30055/30055.DS990229-DS990237.nuc.fsa' \
  --exclude='30065/30065.DS990238-DS990259.nuc.fsa' \
  --exclude='30371/30371.EQ973628-EQ973700.nuc.fsa' \
  --exclude='31437/31437.GG666849-GG666962.nuc.fsa' \
  --exclude='32433/32433.EQ973213-EQ973245.nuc.fsa' \
  --exclude='32435/32435.JH636028-JH636042.nuc.fsa' \
  --exclude='32437/32437.EQ973175-EQ973212.nuc.fsa' \
  --exclude='32439/32439.EQ973355-EQ973418.nuc.fsa' \
  --exclude='32441/32441.JH636043-JH636047.nuc.fsa' \
  --exclude='32443/32443.JH114352-JH114390.nuc.fsa' \
  --exclude='32445/32445.EQ973125-EQ973174.nuc.fsa' \
  --exclude='32447/32447.JH114330-JH114351.nuc.fsa' \
  --exclude='32449/32449.JH636016-JH636027.nuc.fsa' \
  --exclude='32451/32451.JH114320-JH114329.nuc.fsa' \
  --exclude='32503/32503.GG696045-GG696091.nuc.fsa' \
  --exclude='38347/38347.GG705209-GG705226.nuc.fsa' \
  --exclude='38349/38349.GG705173-GG705208.nuc.fsa' \
  --exclude='38351/38351.GG705149-GG705172.nuc.fsa' \
  --exclude='38353/38353.GG705227-GG705261.nuc.fsa' \
  --exclude='38355/38355.GG730105-GG730119.nuc.fsa' \
  --exclude='38359/38359.GG698738-GG698759.nuc.fsa' \
  --exclude='38765/38765.GG774702-GG774758.nuc.fsa' \
  --exclude='38767/38767.GG774969-GG775029.nuc.fsa' \
  --exclude='38771/38771.GG774949-GG774968.nuc.fsa' \
  --exclude='38773/38773.GL635653-GL635725.nuc.fsa' \
  --exclude='39357/39357.GL622500-GL622537.nuc.fsa' \
  --exclude='39375/39375.JH594448-JH594450.nuc.fsa' \
  --exclude='40009/40009.GL622538-GL622578.nuc.fsa' \
  --exclude='40011/40011.GL945018-GL945042.nuc.fsa' \
  --exclude='40013/40013.GL945043-GL945089.nuc.fsa' \
  --exclude='41951/41951.GG774759-GG774794.nuc.fsa' \
  --exclude='41953/41953.GG774795-GG774888.nuc.fsa' \
  --exclude='41955/41955.GL945090-GL945162.nuc.fsa' \
  --exclude='41959/41959.GL622625-GL622685.nuc.fsa' \
  --exclude='46373/46373.JH370371-JH370376.nuc.fsa' \
  --exclude='46377/46377.JH992940-JH992954.nuc.fsa' \
  --exclude='46407/46407.JH126487-JH126561.nuc.fsa' \
  --exclude='46809/46809.GL538213-GL538351.nuc.fsa' \
  --exclude='48509/48509.GL882580-GL882601.nuc.fsa' \
  --exclude='48511/48511.GL882602-GL882698.nuc.fsa' \
  --exclude='50511/50511.GL405246-GL405259.nuc.fsa' \
  --exclude='51373/51373.GL405225-GL405234.nuc.fsa' \
  --exclude='52085/52085.JH594435-JH594447.nuc.fsa' \
  --exclude='64801/64801.JH724079-JH724084.nuc.fsa' \
  --exclude='64803/64803.JH724085-JH724109.nuc.fsa' \
  --exclude='64805/64805.JH724110-JH724131.nuc.fsa' \
  --exclude='64807/64807.JH724132-JH724152.nuc.fsa' \
  --exclude='64809/64809.JH724153-JH724172.nuc.fsa' \
  --exclude='64811/64811.JH724173-JH724180.nuc.fsa' \
  --exclude='64813/64813.JH724181-JH724187.nuc.fsa' \
  --exclude='64815/64815.JH724188-JH724192.nuc.fsa' \
  --exclude='64817/64817.JH724193-JH724205.nuc.fsa' \
  --exclude='64819/64819.JH724206-JH724214.nuc.fsa' \
  --exclude='64821/64821.JH724215-JH724225.nuc.fsa' \
  --exclude='64823/64823.JH724314-JH724323.nuc.fsa' \
  --exclude='64825/64825.JH724226-JH724240.nuc.fsa' \
  --exclude='64827/64827.JH724241-JH724259.nuc.fsa' \
  --exclude='64829/64829.JH724307-JH724313.nuc.fsa' \
  --exclude='64831/64831.JH951901-JH951906.nuc.fsa' \
  --exclude='64833/64833.JH724260-JH724267.nuc.fsa' \
  --exclude='64835/64835.JH724268-JH724281.nuc.fsa' \
  --exclude='64837/64837.JH724282-JH724293.nuc.fsa' \
  --exclude='64839/64839.JH724294-JH724306.nuc.fsa' \
  --exclude='64883/64883.JH976495-JH976499.nuc.fsa' \
  --exclude='64885/64885.JH976485-JH976494.nuc.fsa' \
  --exclude='64887/64887.JH976471-JH976484.nuc.fsa' \
  --exclude='64889/64889.JH976465-JH976470.nuc.fsa' \
  --exclude='64891/64891.JH976452-JH976464.nuc.fsa' \
  --exclude='64893/64893.JH976524-JH976534.nuc.fsa' \
  --exclude='71525/71525.JH815482-JH815490.nuc.fsa' \
  --exclude='71527/71527.JH815491-JH815504.nuc.fsa' \
  --exclude='71529/71529.JH815524-JH815532.nuc.fsa' \
  --description="HMP reference genomes for stool target genera (Alistipes, Bacteroides, Bifidobacterium, Coprococcus, Dorea, Eubacterium, Faecalibacterium, Parabacteroides, Roseburia, Ruminococcus); nucleotide FASTA, GenBank where no usable FASTA"
```
