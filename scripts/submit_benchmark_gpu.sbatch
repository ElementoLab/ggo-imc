#!/bin/bash
#SBATCH --job-name=imc_integration_benchmark
#SBATCH --partition=scu-gpu
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=08:00:00
#SBATCH --output=/athena/elementolab/scratch/juk4007/sc_tools/logs/benchmark_gpu_%j.log
#SBATCH --error=/athena/elementolab/scratch/juk4007/sc_tools/logs/benchmark_gpu_%j.err

# Integration benchmark on ggo_human IMC data (GPU node)
# CytoVI + Harmony + ComBat + IMC Phenotyping on ~250K cells with arcsinh normalization
#
# Submit:
#   cd /athena/elementolab/scratch/juk4007/sc_tools
#   sbatch projects/imc/ggo_human/scripts/submit_benchmark_gpu.sbatch

set -euo pipefail

SCRATCH="/athena/elementolab/scratch/juk4007/sc_tools"
cd "$SCRATCH"
mkdir -p logs

echo "=== $(date) === Integration benchmark (GPU) ==="
echo "Node: $(hostname)"
echo "GPU:"
nvidia-smi || echo "nvidia-smi failed"

# Activate conda env
eval "$(conda shell.bash hook 2>/dev/null)" || source ~/.bashrc
conda activate sc_tools

echo "Python: $(python --version)"
python -c "import torch; print('CUDA available:', torch.cuda.is_available(), '| Device:', torch.cuda.get_device_name(0) if torch.cuda.is_available() else 'N/A')"

# Run benchmark
python projects/imc/ggo_human/scripts/run_integration_benchmark.py

echo "=== $(date) === Done ==="
