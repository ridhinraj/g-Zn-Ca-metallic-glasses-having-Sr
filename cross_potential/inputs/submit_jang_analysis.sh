#!/bin/bash
# Per-atom analysis of the Jang validation runs. Run from ~/W1.
#   bash jang/submit_jang_analysis.sh            # dry run, shows what it would do
#   bash jang/submit_jang_analysis.sh --go
#
# Two stages, independent, submit together:
#   JVor  per-atom Voronoi on the relaxed 300 K configs   (~5 min each)
#   JDan  Falk-Langer local strain on the mechanics dumps (~1-2 h each)
set -u
GO=0; PART=mediumq; SHARDS=3
while [ $# -gt 0 ]; do case "$1" in --go) GO=1;; --shards) SHARDS=$2; shift;; --partition) PART=$2; shift;; esac; shift; done
cd "$HOME/W1" || exit 1

CFG=(configs_jang/for_mechanics/jang_R*_s*.data)
DUMPS=($(ls runs_jang/mechanics/*_jang_R*_s*/{tensile,compression}.dump 2>/dev/null))
echo "relaxed configs : ${#CFG[@]}"
echo "mechanics dumps : ${#DUMPS[@]}"
[ ${#CFG[@]} -gt 0 ] || { echo "no configs_jang/for_mechanics/*.data -- has j03_relax run?"; exit 1; }
mkdir -p voro_peratom/out_jang voro_peratom/logs dumpan/out_jang dumpan/logs

# ---------- stage 1: Voronoi ----------
cat > jang/job_JVor.sh <<EOT
#!/bin/bash
#SBATCH --partition=$PART
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=${#CFG[@]}
#SBATCH --time=0-04:00:00
#SBATCH --job-name=JVor
#SBATCH --output=voro_peratom/logs/JVor_%j.out
#SBATCH --error=voro_peratom/logs/JVor_%j.err
module load apps/anaconda3/2024.06
cd \$HOME/W1
export OMP_NUM_THREADS=1
printf '%s\n' ${CFG[@]} | xargs -P ${#CFG[@]} -I{} python3 -I voro_peratom/voro_peratom.py voro_peratom/out_jang {}
EOT

# ---------- stage 2: local strain ----------
for i in $(seq 0 $((SHARDS-1))); do
cat > jang/job_JDan${i}.sh <<EOT
#!/bin/bash
#SBATCH --partition=$PART
#SBATCH --nodes=3
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --time=0-12:00:00
#SBATCH --job-name=JDan${i}
#SBATCH --output=dumpan/logs/JDan${i}_%j.out
#SBATCH --error=dumpan/logs/JDan${i}_%j.err
module load apps/anaconda3/2024.06
cd \$HOME/W1
export OMP_NUM_THREADS=4
python3 -I jang/analyze_dumps_jang.py \$HOME/W1 dumpan/out_jang \\
        --shard ${i} --nshards ${SHARDS} --files ${DUMPS[@]}
EOT
done

echo "job scripts written: jang/job_JVor.sh, jang/job_JDan{0..$((SHARDS-1))}.sh"
if [ $GO = 1 ]; then
  sbatch jang/job_JVor.sh
  for i in $(seq 0 $((SHARDS-1))); do sbatch jang/job_JDan${i}.sh; done
else
  echo "DRY RUN. Add --go to submit."
fi
