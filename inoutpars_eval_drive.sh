#!/usr/bin/bash
set -euo pipefail

source_dir=../syntesim/data

cost_gain_open=5
cost_loss_open=1
echo "gain open=$cost_gain_open, loss_open=$cost_loss_open"
parallel --progress ./inoutpars_eval_one.sh {} "$cost_gain_open" "$cost_loss_open" ::: "$source_dir"/*

cost_gain_open=1
cost_loss_open=5
echo "gain open=$cost_gain_open, loss_open=$cost_loss_open"
parallel --progress ./inoutpars_eval_one.sh {} "$cost_gain_open" "$cost_loss_open" ::: "$source_dir"/*

cost_gain_open=3
cost_loss_open=3
echo "gain open=$cost_gain_open, loss_open=$cost_loss_open"
parallel --progress ./inoutpars_eval_one.sh {} "$cost_gain_open" "$cost_loss_open" ::: "$source_dir"/*
