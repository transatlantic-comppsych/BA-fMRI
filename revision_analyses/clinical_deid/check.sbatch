#!/bin/bash
#SBATCH --job-name=deidchk
#SBATCH --mem=32g
#SBATCH --time=01:00:00
#SBATCH --output=/data/MBDU/ainielsond/claude_help_with_CBT_paper/clinical_deid/check_%j.out
# --- configurable paths: config/paths.sh (export REV_DIR etc. to override; sbatch: --export=ALL,REV_DIR=...) ---
_d=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); _r=$_d
while [ ! -f "$_r/config/paths.sh" ] && [ "$_r" != / ]; do _r=$(dirname "$_r"); done
[ -f "$_r/config/paths.sh" ] || _r=${REVISION_ANALYSES_DIR:-/data/MBDU/ainielsond/BA-fMRI/revision_analyses}
source "$_r/config/paths.sh"
_rel=${_d#"$_r"}; [ "$_rel" != "$_d" ] && mkdir -p "$REV_DIR$_rel" && cd "$REV_DIR$_rel"   # work in the matching folder under REV_DIR
module load python
python "$_r"/clinical_deid/check.py 2>&1 | grep -v Warning
