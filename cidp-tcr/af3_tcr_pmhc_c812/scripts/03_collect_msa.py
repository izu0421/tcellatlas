#!/usr/bin/env python3
"""Flatten Stage-1 output into msa/<name>_data.json and write the Stage-2 shard lists.

run_data_pipeline writes outputs_msa/<shard>/<name>/<name>_data.json; inference wants one
flat directory. Anything missing is reported rather than silently skipped.
"""
import os
import shutil
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SIZE = int(os.environ.get("INFER_SHARD_SIZE", 20))
msa = ROOT / "msa"
msa.mkdir(exist_ok=True)

wanted = sorted(p.stem for p in (ROOT / "inputs").glob("*.json"))
found = []
for name in wanted:
    dst = msa / f"{name}_data.json"
    if dst.exists() and dst.stat().st_size > 0:
        found.append(name)
        continue
    hits = list((ROOT / "outputs_msa").glob(f"*/{name}/{name}_data.json"))
    if hits:
        shutil.copy2(hits[0], dst)
        found.append(name)

missing = [n for n in wanted if n not in set(found)]
print(f"MSA ready: {len(found)}/{len(wanted)}")
if missing:
    print(f"MISSING {len(missing)}, e.g. {missing[:5]}", file=sys.stderr)

shards = [found[i:i + SIZE] for i in range(0, len(found), SIZE)]
(ROOT / "job_lists").mkdir(exist_ok=True)
for i, s in enumerate(shards, 1):
    (ROOT / "job_lists" / f"infer_{i:03d}.txt").write_text("\n".join(s) + "\n")
(ROOT / "n_infer_shards.txt").write_text(f"{len(shards)}\n")
print(f"{len(found)} jobs -> {len(shards)} inference shards of <= {SIZE}")
if missing:
    sys.exit(1)
