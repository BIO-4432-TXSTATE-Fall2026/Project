# `hmp/subjects`

The sample-to-subject table of HMP 2012 from the curatedMetagenomicData curation
(`HMP_2012_sample.tsv`), pinned to one commit of `waldronlab/curatedMetagenomicDataCuration`.
`hmp_project split` reads its `sample_id` (the `SRS` ID) and `subject_id`
(`HMP_2012_<RANDSID>`) columns so that all of a person's samples fall in one part of the
split.

```sh
pixi run new hmp/subjects --dataset=github \
  --prefix=waldronlab/curatedMetagenomicDataCuration/9af7b08c4e2cabdae4a30b58961c1f8e3e57dea7 \
  --include=inst/curated/HMP_2012/HMP_2012_sample.tsv \
  --description="curatedMetagenomicData curation of HMP 2012, sample (SRS) to subject table, pinned to one commit of waldronlab/curatedMetagenomicDataCuration"
pixi run sync manifests/hmp/subjects.json
```

1 file, 247 KB, at `data/hmp/subjects/inst/curated/HMP_2012/HMP_2012_sample.tsv`. The prefix
ends in a full commit SHA, not a branch, so the file cannot change under the lock. GitHub
sends an ETag but no modification time, so the lock records the Unix epoch for it.

## Used by

- `hmp_project split`, for the subject of each stool and tongue-dorsum sample.

## Traps

- It maps 273 of the 274 stool and tongue-dorsum samples. `SRS023176` (stool) is absent; its
  NCBI BioSample subject has no other sample in the locks, so `split` treats it as its own
  subject.
