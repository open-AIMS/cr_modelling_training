#!/bin/bash
# Deploy the course and a pinned bayesnec to the cluster.
#
#   ./hpc/deploy.sh                  # export, copy
#   ./hpc/deploy.sh --ref <ref>      # pin a different bayesnec commit
#
# The bayesnec source is an export of a commit rather than of a working tree, so
# that what produced a published number can be recovered. The course itself is
# copied from the working tree, because the scripts are usually still being
# edited when a long job is wanted; the commit of the course is recorded in each
# provenance file it writes.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."

# shellcheck source=/dev/null
[ -f hpc/local.conf ] && . ./hpc/local.conf

BAYESNEC_REF="${BAYESNEC_REF:-948bba70}"
for a in "$@"; do
  case "$a" in
    --ref) shift; BAYESNEC_REF="$1" ;;
    -*) echo "unknown option: $a" >&2; exit 2 ;;
  esac
  shift || true
done

HOST="${HOST:-}"
[ -n "$HOST" ] || {
  echo "HOST is not set. Copy hpc/local.conf.example to hpc/local.conf." >&2
  exit 1; }
DEST="${DEST:-/export/scratch/${HOST%%@*}/cr-course}"
BAYESNEC_REPO="${BAYESNEC_REPO:-../bayesnec}"

[ -d "$BAYESNEC_REPO/.git" ] || {
  echo "BAYESNEC_REPO=$BAYESNEC_REPO is not a git checkout" >&2; exit 1; }

echo "=== exporting bayesnec $BAYESNEC_REF"
COMMIT=$(git -C "$BAYESNEC_REPO" rev-parse "$BAYESNEC_REF")
VERSION=$(git -C "$BAYESNEC_REPO" show "$COMMIT:DESCRIPTION" | sed -n 's/^Version: //p')
rm -rf .bayesnec-src; mkdir -p .bayesnec-src
git -C "$BAYESNEC_REPO" archive "$COMMIT" | tar -x -C .bayesnec-src
echo "    $VERSION at $COMMIT"

echo "=== copying to $HOST:$DEST"
ssh "$HOST" "mkdir -p $DEST/logs"
printf '%s\n' "$COMMIT" > .bayesnec-src.commit
rsync -a --delete .bayesnec-src/ "$HOST:$DEST/bayesnec-src/"
rsync -a .bayesnec-src.commit "$HOST:$DEST/bayesnec-src.commit"
rsync -a hpc/ "$HOST:$DEST/hpc/"

# The course checkout, without the directories a cluster job never reads. The
# fitted objects are excluded deliberately: a job here writes tables and screen
# results, and the archive is built on the workstation.
#
# The two output directories are excluded because the cluster writes them and
# the workstation only reads them back. Deploying them sends the workstation's
# older copies over results a running job has already written: on 2026-12-21 a
# deploy made while the screen array was running reverted seven of its thirteen
# result files to the September run, and the fitted sets under ignore/ were all
# that saved the five hours. Excluding them also makes each script's skip of
# work whose output exists do what it was written for, which is to recover a
# timed-out subset of a job from that job's own output.
rsync -a --delete \
  --exclude '.git/' --exclude 'docs/' --exclude '_freeze/' --exclude '.quarto/' \
  --exclude 'ignore/' --exclude 'vignettes/fits/' --exclude 'prompts/' \
  --exclude 'dist/' --exclude '*.RData' --exclude '*.rds' \
  --exclude 'notes/module5-model-screen/' --exclude 'vignettes/data/' \
  ./ "$HOST:$DEST/cr_modelling_training/"
rm -rf .bayesnec-src .bayesnec-src.commit

cat <<TXT

install:  ssh $HOST 'cd $DEST && module load slurm && sbatch hpc/run.install'
screen:   ssh $HOST 'cd $DEST && module load slurm && sbatch --dependency=afterok:<id> --array=1-13 hpc/run.screen'
grouping: ssh $HOST 'cd $DEST && module load slurm && sbatch --dependency=afterok:<id> hpc/run.grouping'
fetch:    ./hpc/fetch.sh
TXT
