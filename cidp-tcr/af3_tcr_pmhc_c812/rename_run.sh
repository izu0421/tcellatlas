#!/bin/bash
# Rename this run folder once the fold is finished.
#
# Only the 812 shard symlinks in inputs_msa/ hold the old absolute path (config.sh derives
# ROOT from its own location, and no script hardcodes the folder), so the rename is a mv
# plus a relink. The links are rebuilt RELATIVE (ln -rs), so a later rename needs no fixing.
#
# usage: ./rename_run.sh af3_tcr_pmhc_c812
set -euo pipefail
NEW="${1:?usage: rename_run.sh <new-folder-name>}"
OLD_DIR="$(cd "$(dirname "$0")" && pwd)"
PARENT="$(dirname "${OLD_DIR}")"
NEW_DIR="${PARENT}/${NEW}"

[[ -e "${NEW_DIR}" ]] && { echo "refusing: ${NEW_DIR} already exists"; exit 1; }

# Never rename under a live job: the sbatch scripts resolve paths at run time.
LIVE=$(squeue -u "${USER}" -h -o "%j" | grep -cE '^af3_(msa|stage2|infer)$' || true)
if [[ "${LIVE}" -gt 0 ]]; then
    echo "refusing: ${LIVE} af3 job(s) still queued or running - rename after they finish"
    exit 1
fi

mv "${OLD_DIR}" "${NEW_DIR}"
cd "${NEW_DIR}"
n=0
for l in inputs_msa/shard_*/*.json; do
    tgt="inputs/$(basename "$l")"
    [[ -e "$tgt" ]] || { echo "missing target for $l"; exit 1; }
    ln -sfr "$tgt" "$l"
    n=$((n+1))
done
echo "renamed -> ${NEW_DIR}"
echo "relinked ${n} shard symlinks (now relative)"
echo "dangling: $(find inputs_msa -type l ! -exec test -e {} \; -print | wc -l)"
