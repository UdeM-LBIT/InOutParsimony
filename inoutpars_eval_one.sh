#!/usr/bin/bash
set -euo pipefail

dest_dir=data/sim/raw
source_file=$1
cost_gain_open=$2
cost_loss_open=$3
cost_loss_ext=3
temperature=0

prefix="$(basename "$source_file" ".nhx")"
dest_file="$dest_dir/${prefix}_eval-go$cost_gain_open-lo$cost_loss_open-le$cost_loss_ext-temp$temperature.txt"

if [[ ! -f $source_file ]]; then
    echo "source file '$source_file' does not exist"
    exit 1
fi

if [[ -f $dest_file ]]; then
    exit 0
fi

inoutpars -i "$source_file" solutions \
    --gain-open="$cost_gain_open" \
    --gain-ext="1" \
    --loss-open="$cost_loss_open" \
    --loss-ext="$cost_loss_ext" \
    --temperature="$temperature" \
    avg \
    >"$dest_file"
