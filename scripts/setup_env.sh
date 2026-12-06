#!/bin/bash
#SBATCH --job-name=setup_sc_tools
#SBATCH --partition=scu-cpu
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --output=/athena/elementolab/scratch/juk4007/sc_tools/logs/setup_env_%j.log
#SBATCH --error=/athena/elementolab/scratch/juk4007/sc_tools/logs/setup_env_%j.err

# Setup conda environment for integration benchmark on brb HPC.
# Submit:
#   cd /athena/elementolab/scratch/juk4007/sc_tools
#   mkdir -p logs
#   sbatch projects/imc/ggo_human/scripts/setup_env.sh

set -euo pipefail

SCRATCH="/athena/elementolab/scratch/juk4007/sc_tools"
cd "$SCRATCH"

echo "=== $(date) === Setting up sc_tools conda env ==="
echo "Node: $(hostname)"

# Activate conda
eval "$(conda shell.bash hook 2>/dev/null)" || source ~/.bashrc

# Remove old broken env if exists
conda env remove -n sc_tools -y 2>/dev/null || true

# Create fresh env with python 3.11
echo "=== Creating conda env sc_tools (python=3.11) ==="
conda create -n sc_tools python=3.11 -y
conda activate sc_tools
echo "Python: $(python --version)"

# Install all dependencies in one shot
echo "=== Installing packages ==="
pip install --no-cache-dir \
    "numpy<2" \
    scipy h5py \
    scanpy anndata mudata \
    scvi-tools \
    harmonypy \
    plotly jinja2 \
    igraph leidenalg \
    matplotlib seaborn \
    scikit-learn \
    pandas

# Install sc_tools in editable mode (no-deps since we installed everything above)
echo "=== Installing sc_tools ==="
pip install -e . --no-deps

# Verify
echo "=== Verifying imports ==="
python -c "
import numpy; print('numpy:', numpy.__version__)
import scanpy; print('scanpy:', scanpy.__version__)
import anndata; print('anndata:', anndata.__version__)
import scvi; print('scvi-tools:', scvi.__version__)
import harmonypy; print('harmonypy: OK')
import sc_tools; print('sc_tools: OK')
from sc_tools.pp.integrate import run_harmony, run_cytovi, run_combat
print('integration methods: OK')
from sc_tools.bm.integration import compare_integrations
print('benchmark: OK')
from sc_tools.qc.report import generate_post_integration_report
print('report: OK')
import torch; print('torch:', torch.__version__, 'cuda:', torch.cuda.is_available())
"

echo "=== $(date) === Setup complete ==="
