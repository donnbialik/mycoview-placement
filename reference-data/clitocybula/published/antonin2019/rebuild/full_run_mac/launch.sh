#!/bin/bash
export PATH=$HOME/mycoview/mamba/envs/antonin2019/bin:$HOME/mycoview/mamba/envs/antonin2019-py/bin:/usr/bin:/bin:/usr/sbin:/sbin
export THREADS=6
cd $HOME/tmp/antonin2019-wt
echo "START $(date -u +%Y-%m-%dT%H:%M:%SZ)" > $HOME/tmp/antonin2019-full/run.status
caffeinate -is scripts/published/run_antonin2019.sh $HOME/tmp/antonin2019-full full
rc=$?
echo "END $(date -u +%Y-%m-%dT%H:%M:%SZ) rc=$rc" >> $HOME/tmp/antonin2019-full/run.status
