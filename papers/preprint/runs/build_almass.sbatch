#!/bin/bash
# Build the ALMaSS binary of the preprint runs from $ALMASS_SRC:
#   $WS/build_flower/almass_cmd   Release with -D__FLOWERTESTING, which writes the daily flower outputs
#                                 (PollenNectarResourcesTOV/Habitat.txt, Total_PollenNectarResources.txt)
#   ./submit.sh runs/build_almass.sbatch
#SBATCH -c 16
#SBATCH --mem=32G
#SBATCH -t 02:00:00
#SBATCH -J flower_build
set -euo pipefail
${BUILD_ACTIVATE:+eval "$BUILD_ACTIVATE"}
git -C "$ALMASS_SRC" rev-parse HEAD > "$WS/build_commit.txt" 2>/dev/null || true
cmake -S "$ALMASS_SRC" -B "$WS/build_flower" -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_FLAGS="-D__FLOWERTESTING"
cmake --build "$WS/build_flower" --target almass_cmd -j "${SLURM_CPUS_PER_TASK:-16}"
ls -la "$WS/build_flower/almass_cmd"
