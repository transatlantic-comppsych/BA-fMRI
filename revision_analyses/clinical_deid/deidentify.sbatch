#!/bin/bash
#SBATCH --job-name=deid
#SBATCH --mem=48g
#SBATCH --cpus-per-task=2
#SBATCH --time=02:00:00
#SBATCH --output=/data/MBDU/ainielsond/claude_help_with_CBT_paper/clinical_deid/deid_%j.out
# --- configurable paths: config/paths.sh (export REV_DIR etc. to override; sbatch: --export=ALL,REV_DIR=...) ---
_d=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); _r=$_d
while [ ! -f "$_r/config/paths.sh" ] && [ "$_r" != / ]; do _r=$(dirname "$_r"); done
[ -f "$_r/config/paths.sh" ] || _r=${REVISION_ANALYSES_DIR:-/data/MBDU/ainielsond/BA-fMRI/revision_analyses}
source "$_r/config/paths.sh"
_rel=${_d#"$_r"}; [ "$_rel" != "$_d" ] && mkdir -p "$REV_DIR$_rel" && cd "$REV_DIR$_rel"   # work in the matching folder under REV_DIR
module load python
export OMP_NUM_THREADS=1
python "$_r"/clinical_deid/deidentify.py
