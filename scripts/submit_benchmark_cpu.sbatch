#!/bin/bash
#SBATCH --job-name=imc_integration_benchmark_cpu
#SBATCH --partition=scu-cpu
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=18:00:00
#SBATCH --output=/athena/elementolab/scratch/juk4007/sc_tools/logs/benchmark_cpu_%j.log
#SBATCH --error=/athena/elementolab/scratch/juk4007/sc_tools/logs/benchmark_cpu_%j.err

# Integration benchmark on ggo_human IMC data (CPU fallback)
# CytoVI + Harmony + ComBat + IMC Phenotyping on ~250K cells with arcsinh normalization
# NOTE: CytoVI on CPU is significantly slower (~2-4hrs vs ~20min on GPU)
#
# Submit:
#   cd /athena/elementolab/scratch/juk4007/sc_tools
#   sbatch projects/imc/ggo_human/scripts/submit_benchmark_cpu.sbatch

set -euo pipefail

SCRATCH="/athena/elementolab/scratch/juk4007/sc_tools"
cd "$SCRATCH"
mkdir -p logs

echo "=== $(date) === Integration benchmark (CPU) ==="
echo "Node: $(hostname)"

# Activate conda env
eval "$(conda shell.bash hook 2>/dev/null)" || source ~/.bashrc
conda activate sc_tools

echo "Python: $(python --version)"

# Run benchmark
python projects/imc/ggo_human/scripts/run_integration_benchmark.py

echo "=== $(date) === Done ==="
