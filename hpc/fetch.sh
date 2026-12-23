#!/bin/bash
# Bring back what the cluster jobs wrote: the module 5 screen results and the
# module 8 tables. Nothing else in the deployed checkout is authoritative, so
# only these two sets are copied, and each is copied into the working tree it
# came from.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."

# shellcheck source=/dev/null
[ -f hpc/local.conf ] && . ./hpc/local.conf
HOST="${HOST:?HOST is not set; copy hpc/local.conf.example to hpc/local.conf}"
DEST="${DEST:-/export/scratch/${HOST%%@*}/cr-course}"
SRC="$HOST:$DEST/cr_modelling_training"

echo "=== module 5 screen"
rsync -av "$SRC/notes/module5-model-screen/" notes/module5-model-screen/

echo "=== module 8 tables"
rsync -av "$SRC/vignettes/data/" vignettes/data/

echo "=== logs"
mkdir -p ignore/hpc-logs
rsync -av "$HOST:$DEST/logs/" ignore/hpc-logs/
