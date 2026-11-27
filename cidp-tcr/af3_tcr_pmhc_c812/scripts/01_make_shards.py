#!/usr/bin/env python3
"""Assign input JSONs to Stage-1 (MSA) shards, incrementally.

Each shard is a directory the data pipeline is pointed at with --input_dir, so MMseqs runs
one batched search per shard and deduplicates chains across the whole batch (40 complexes
share ~58 unique sequences, so batching saves far more than job-level dedup would).

Incremental by design, because the panel grew from 309 to 812 complexes while the first
eight shards were already queued or running:
  - a complex that already has an MSA (msa/ or outputs_msa/) is never re-searched;
  - a complex already assigned to a shard is left in that shard, untouched;
  - only genuinely new complexes get new shards, numbered after the existing ones.
It therefore never rewrites a shard an in-flight job is reading. It prints the new shard
range so the follow-up array can be submitted for exactly those.
"""
import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SIZE = int(os.environ.get("MSA_SHARD_SIZE", 40))

inputs = sorted((ROOT / "inputs").glob("*.json"))
if not inputs:
    sys.exit("no inputs/*.json")

assigned = {f.name for f in (ROOT / "inputs_msa").glob("shard_*/*.json")}
done = {p.name.replace("_data.json", ".json")
        for p in list((ROOT / "msa").glob("*_data.json"))
        + list((ROOT / "outputs_msa").glob("*/*/*_data.json"))}

todo = [f for f in inputs if f.name not in assigned and f.name not in done]
existing = sorted((ROOT / "inputs_msa").glob("shard_*"))
start = max((int(d.name.split("_")[1]) for d in existing), default=0)

print(f"inputs: {len(inputs)}  already sharded: {len(assigned)}  "
      f"already have an MSA: {len(done)}  new: {len(todo)}")

new_shards = [todo[i:i + SIZE] for i in range(0, len(todo), SIZE)]
for i, shard in enumerate(new_shards, start + 1):
    d = ROOT / "inputs_msa" / f"shard_{i:03d}"
    d.mkdir(parents=True, exist_ok=True)
    for f in shard:
        link = d / f.name
        if not link.exists():
            link.symlink_to(f.resolve())

total = start + len(new_shards)
(ROOT / "n_msa_shards.txt").write_text(f"{total}\n")
if new_shards:
    lo, hi = start + 1, total
    (ROOT / "new_msa_shards.txt").write_text(f"{lo}-{hi}\n")
    print(f"{len(todo)} new complexes -> shards {lo}-{hi} (<= {SIZE} each); "
          f"{total} shards in total")
else:
    (ROOT / "new_msa_shards.txt").write_text("")
    print("nothing new to search")

# every input must be covered exactly once, or inference would silently miss complexes
cover = [f.name for f in (ROOT / "inputs_msa").glob("shard_*/*.json")]
dup = {n for n in cover if cover.count(n) > 1}
uncovered = {f.name for f in inputs} - set(cover) - done
if dup or uncovered:
    sys.exit(f"ERROR duplicates={sorted(dup)[:5]} uncovered={sorted(uncovered)[:5]}")
print(f"check: {len(set(cover))} complexes covered, no duplicates")
