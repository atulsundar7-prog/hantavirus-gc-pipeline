#!/bin/bash
set -e
export PATH=~/miniforge3/envs/mmgbsa/bin:$PATH
cd "$(dirname "$0")"
pdb4amber -i 5LJY_chainA_raw.pdb -o 5LJY_chainA_clean.pdb
