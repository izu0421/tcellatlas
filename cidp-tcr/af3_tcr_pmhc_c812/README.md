# AF3 fold of the 812 TCR-peptide-MHC complexes worth folding

(The folder is still named `af3_strong309` from when the panel was the 309 strong binders;
it was not renamed because jobs were in flight against these paths.)

Self-contained. `./submit_all.sh` runs the whole thing; every stage skips work that is
already done, so resubmitting after a timeout or a failed shard is safe.

## What is being folded
`af3_panel_c812.csv` / `af3_manifest_c812.csv`, built by `../3_13_expand_fold_panel.py`:
every paired 10x clonotype within tcrdist 28 of a GBS myelin-specific beta chain
(Sukenikova 2024) whose donor is HLA-typed, paired with a myelin 15-mer on one of that
donor's own class II molecules, where **either**

- the 15-mer is the epitope the matched GBS clone was shown to respond to (tier 1 or 2) --
  worth folding at any predicted affinity, because that evidence does not come from
  NetMHCIIpan at all; **or**
- NetMHCIIpan 4.2 predicts it binds well (%Rank_EL <= 2).

812 complexes, 337 TCRs, 22 donors, 33 alleles, 50 peptides. This drops the 1,137 complexes
of the full radius-28 panel that are weak binders to a peptide the GBS clone was never shown
to respond to (929 of them tier 4, the weakest category on both axes).

| tier | strong | weak |
|---|---|---|
| 1 (d<=12, epitope mapped) | 2 | 7 |
| 2 (d<=28, epitope mapped) | 33 | 106 |
| 3 (antigen scan, locus annotated) | 122 | 159 |
| 4 (antigen scan, DR assumed) | 152 | 231 |

The panel grew from 309 to 812 after Stage 1 had started. The 309 are carried over verbatim:
job names depend only on the search radius, so they are identical across panels, and
`3_13` prefers the already-running row wherever the union held two 15-mer windows of the
same binding core. Nothing in flight was renamed, re-searched or re-folded.

Five chains each - A TRA, B TRB, C peptide, D MHC-alpha, E MHC-beta - 864-882 residues,
median 875. Built by `../3_12_make_af3_inputs.py`; each chain's `description` carries its own
provenance, so a complex is self-explanatory without this folder.

## Strategy
Same two-stage split as `yy/protein_dna/af3_screen_n100_rho0.6`, and the same engine: stock
**AlphaFast** with the `alphafastdb` MMseqs and mmCIF databases, nothing mounted over the
code in the image. The MSA and template search runs once, separately; inference then runs
with `--norun_data_pipeline`. (alphaAIRR, the immune-receptor fork, is faster but less
proven, so it is deliberately not used here.)

Unlike the protein_dna screen there is no MSA reuse across jobs: there, 6,400 jobs shared 32
MSAs because only the DNA chains varied. Here every complex has a different peptide, and
deduplicating on (TCR, MHC) would only take 309 searches down to 238 - not worth running the
peptide with a hand-written empty MSA to achieve. The saving comes from batching instead:
each Stage-1 job points the data pipeline at a directory of 40 complexes with
`--batch_size 40`, so MMseqs does one batched search rather than 40 separate ones.

## Layout
- `inputs/` - 309 AF3 JSONs (native `alphafold3` dialect)
- `inputs_msa/shard_NNN/` - symlinks, 40 per shard, built by `scripts/01_make_shards.py`
- `outputs_msa/shard_NNN/<name>/<name>_data.json` - Stage 1 output (MSA + templates embedded)
- `msa/<name>_data.json` - flattened by `scripts/03_collect_msa.py`
- `job_lists/infer_NNN.txt` - 20 complexes per Stage-2 GPU job
- `outputs/<name>/` - the folded models, confidences and ranking scores
- `logs/` - SLURM logs

## Running
```
./submit_all.sh          # Stage 1 array -> (dependency) collect + Stage 2 array
```
or by hand:
```
source ./config.sh
python3 scripts/01_make_shards.py
sbatch -A $SLURM_ACCOUNT -p $SLURM_PARTITION --gres=$SLURM_GPU_GRES \
       --array=1-$(cat n_msa_shards.txt)%$MSA_THROTTLE scripts/02_msa.sbatch
python3 scripts/03_collect_msa.py        # after Stage 1
sbatch -A $SLURM_ACCOUNT -p $SLURM_PARTITION --gres=$SLURM_GPU_GRES \
       --array=1-$(cat n_infer_shards.txt) scripts/04_infer.sbatch
```

`config.sh` holds every path and the SLURM account/partition. `TEICHLAB-SL2-GPU` maps to QoS
`gpu1` (64 concurrent GPUs), so all Stage-2 shards can run at once.

Note the sbatch files source `"${SLURM_SUBMIT_DIR}/config.sh"`, not a path relative to the
script: SLURM copies submitted scripts to `/var/spool/...` before running them, so
`dirname "${BASH_SOURCE[0]}"` does not point here inside the job. Keep that pattern if you
edit them (this bit the protein_dna run).

## Status (25 Nov 2026)
Stage-1 shard 1 ran as a pilot and **completed in 40m11s with 40/40 MSAs**, which confirmed
the batched `--input_dir`/`--batch_size` invocation (the one departure from the protein_dna
screen). It also showed why batching matters: AlphaFast deduplicates chains across the batch,
so the 40 complexes needed only **58 unique sequence searches** rather than 200.

| job | what | account |
|---|---|---|
| 41925459 | Stage 1 shard 1 (pilot) - COMPLETED 40m11s | TEICHLAB-SL2-GPU |
| 41926385 | Stage 1 shards 2-8 (the original 309) | TEICHLAB-SL2-GPU |
| 41929533 | Stage 1 shards 9-21 (the 503 added complexes) | TEICHLAB-SL2-GPU |
| 41929535 | collect MSAs, split shards, submit Stage 2 | TEICHLAB-SL2-CPU |

41929535 waits on `afterok:41926385:41929533`, so Stage 2 is submitted only once every one of
the 812 has a `_data.json` (`03_collect_msa.py` exits non-zero otherwise). An earlier chain
job, 41926386, was cancelled because its dependency predated the expansion; an earlier pilot,
41925259, used alphaAIRR and was cancelled.

### Nothing is recomputed
`01_make_shards.py` is incremental and verifies its own work: a complex that already has an
MSA (`msa/` or `outputs_msa/`) is never re-searched, one already assigned to a shard stays
there untouched, only new complexes get new shard numbers, and it exits non-zero if any input
is covered twice or not at all. Stage 2 skips any complex whose `_model.cif` exists. So
re-running any stage, or growing the panel again, costs only the genuinely new work.

## Account change, 2026-11-25

Stage 1 was first submitted on `TEICHMANN-SL3-GPU` (QoS `gpu2`). SLURM estimated the arrays
would not start until 2026-11-30 - `ampere` had 678 jobs pending against 105 running, and the
SL3 association sits at roughly a fifth of the SL2 priority. The arrays were cancelled before
any of them started and resubmitted on `TEICHLAB-SL2-GPU` (QoS `gpu1`), where the pilot shard
had run without waiting. No MSA work was lost: shard 1 keeps its 40 `_data.json` files and
`02_msa.sbatch` skips a shard that is already complete.

## Renaming this folder

The name says 309; the panel is 812. `./rename_run.sh <new-name>` does the rename safely - it
refuses while any `af3_*` job is queued, and rebuilds the 812 `inputs_msa` symlinks as relative
links (they are absolute today, and are the only thing a rename breaks).
