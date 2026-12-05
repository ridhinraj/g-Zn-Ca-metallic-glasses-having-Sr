#!/bin/bash
#SBATCH --partition=mediumq
#SBATCH --nodes=2
#SBATCH --ntasks=40
#SBATCH --time=2-00:00:00
#SBATCH --output=runs_jang/log.jang_%j.out
#SBATCH --error=runs_jang/log.jang_%j.err
#
# Cross-potential validation, Jang/Seol/Lee Mg-Zn-Ca (Calphad 67, 101674).
# One job = one seed at one cooling rate, carried from melt through both
# mechanical tests. Six such jobs cover seeds 1-3 at R1 and R2.
#
# Usage:
#   sbatch --export=ALL,SEED=1,RATE=2 --job-name=jang_R2_s1 jang/submit_jang.sh
#
# Walltime: 40 tasks gives ~16.7 steps/s at 55,296 atoms (measured from the
# main-series logs). R1 ~13 h, R2 ~30 h, so R2 needs the 2-day request.
#
# Requires, relative to ~/W1:
#   potentials/library_jang.meam   potentials/CaZnMg.meam
#   configs_jang/start_s${SEED}.data   (make with: python3 jang/j00_strip_type4.py)

set -e
cd $SLURM_SUBMIT_DIR
mkdir -p runs_jang configs_jang

# ---- guards: fail loudly and early rather than 30 h in ------------------
for f in potentials/library_jang.meam potentials/CaZnMg.meam \
         configs_jang/start_s${SEED}.data; do
  [ -f "$f" ] || { echo "MISSING: $f"; exit 1; }
done

module load apps/lammps/intel/parallel_studio_xe_2020.4.912/22Jul2025/Optional/1
LMP=$HOME/lammps_meam/bin/lmp
MPI=/opt/apps/intel/compilers_and_libraries_2020.4.304/linux/mpi/intel64/bin/mpirun
RUN="$MPI -np $SLURM_NTASKS $LMP"

echo "=== Jang validation  seed=${SEED}  rate=R${RATE}  start $(date) ==="

# ---- 1. melt (skip if already done for this seed) -----------------------
if [ ! -f configs_jang/melt_s${SEED}.restart ]; then
  echo "--- melt seed ${SEED} $(date)"
  $RUN -in jang/j01_melt.lmp -var seed ${SEED}
else
  echo "--- melt seed ${SEED} already present, skipping"
fi

# ---- 2. quench, resuming from the newest checkpoint if one exists -------
# Lost-atom failures are stochastic under this potential. j02 checkpoints
# every 50,000 steps, so retry from the newest checkpoint rather than
# losing the job. Each retry costs at most 50,000 steps of redone work.
set +e
QOK=0
for attempt in 1 2 3 4 5 6; do
  CHK=""
  for f in configs_jang/quench_R${RATE}_s${SEED}.chk.restart.A configs_jang/quench_R${RATE}_s${SEED}.chk.restart.B; do
    [ -f "$f" ] && { [ -z "$CHK" ] || [ "$f" -nt "$CHK" ]; } && CHK="$f"
  done
  RESUME=${CHK:-configs_jang/melt_s${SEED}.restart}
  echo "--- quench R${RATE} seed ${SEED} attempt ${attempt} from ${RESUME} $(date)"
  $RUN -in jang/j02_quench.lmp -var seed ${SEED} -var rate ${RATE} -var resumefile ${RESUME}
  if [ $? -eq 0 ]; then QOK=1; break; fi
  echo "--- quench attempt ${attempt} failed; resuming from newest checkpoint"
  sleep 10
done
set -e
[ $QOK -eq 1 ] || { echo "quench failed after 6 attempts"; exit 1; }

# ---- 3. relax -----------------------------------------------------------
echo "--- relax R${RATE} seed ${SEED} $(date)"
$RUN -in jang/j03_relax.lmp -var seed ${SEED} -var rate ${RATE}

# ---- 4. mechanics, both senses ------------------------------------------
echo "--- tensile R${RATE} seed ${SEED} $(date)"
$RUN -in jang/j04_tensile.lmp -var seed ${SEED} -var rate ${RATE}
echo "--- compression R${RATE} seed ${SEED} $(date)"
$RUN -in jang/j04_compression.lmp -var seed ${SEED} -var rate ${RATE}

echo "=== Jang validation  seed=${SEED}  rate=R${RATE}  done $(date) ==="
