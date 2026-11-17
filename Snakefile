# ggo-imc IMC Snakemake pipeline
# Run from project dir: snakemake -d . -s Snakefile [target]
# Runtime: auto-detected via run_container.sh (Docker on macOS, Apptainer on Linux).
# Local conda: conda activate ggo_imc && SC_TOOLS_RUNTIME=none snakemake -d . -s Snakefile <target>
# Note: the patient rule runs R (scripts/asd.R) directly — sc_tools image does not include R.

configfile: "config.yaml"

ROOT = config["repo_root"]
PROJECT = config["project_rel"]

SENTINEL_DIR = ".snakemake_sentinel"

def sentinel(name):
    return f"{SENTINEL_DIR}/{name}.done"

def run_container(script, args=""):
    cmd = f'cd {ROOT} && ./scripts/run_container.sh {PROJECT} python {script}'
    return cmd + (f' {args}' if args else '')

# ---- Setup / download ----
rule download:
    output: touch(sentinel("download"))
    input: "scripts/download_yaml.py"
    shell: run_container("scripts/download_yaml.py") + f" && touch {sentinel('download')}"

# ---- Figure 1 ----
rule celltype:
    output: touch(sentinel("celltype"))
    input: "scripts/celltype_heatmap_info.py"
    shell: run_container("scripts/celltype_heatmap_info.py") + f" && touch {sentinel('celltype')}"

rule pca:
    output: touch(sentinel("pca"))
    input: "scripts/roi_pca_plot.py"
    shell: run_container("scripts/roi_pca_plot.py") + f" && touch {sentinel('pca')}"

# ---- Figure 2 ----
rule densities_immune:
    output: touch(sentinel("densities_immune"))
    input: "scripts/celltype_differential_abundance.py"
    shell: run_container("scripts/celltype_differential_abundance.py", "lymphoid myeloid") + f" && touch {sentinel('densities_immune')}"

rule t_cell:
    output: touch(sentinel("t_cell"))
    input: "scripts/t_cell_analysis.py"
    shell: run_container("scripts/t_cell_analysis.py") + f" && touch {sentinel('t_cell')}"

rule myeloid:
    output: touch(sentinel("myeloid"))
    input: "scripts/myeloid_analysis.py"
    shell: run_container("scripts/myeloid_analysis.py") + f" && touch {sentinel('myeloid')}"

# ---- Figure 3 ----
rule densities_stromal_and_epithelial:
    output: touch(sentinel("densities_stromal_epithelial"))
    input: "scripts/celltype_differential_abundance.py"
    shell: run_container("scripts/celltype_differential_abundance.py", "stromal epithelial") + f" && touch {sentinel('densities_stromal_epithelial')}"

rule epithelial:
    output: touch(sentinel("epithelial"))
    input: "scripts/epithelial_characterization.py"
    shell: run_container("scripts/epithelial_characterization.py") + f" && touch {sentinel('epithelial')}"

# ---- Figure 4 ----
rule microenvironment:
    output: touch(sentinel("microenvironment"))
    input: "scripts/ue_analysis.py"
    shell: run_container("scripts/ue_analysis.py") + f" && touch {sentinel('microenvironment')}"

# ---- Figure 5 ----
rule pca_group:
    output: touch(sentinel("pca_group"))
    input: "scripts/roi_pca_plot_group.py"
    shell: run_container("scripts/roi_pca_plot_group.py") + f" && touch {sentinel('pca_group')}"

rule patient:
    # NOTE: scripts/asd.R is not yet committed to this repo.
    # Run in ggo_imc conda env (R + dependencies); sc_tools image does not include R.
    output: touch(sentinel("patient"))
    input: "scripts/asd.R"
    shell: f"Rscript scripts/asd.R && touch {sentinel('patient')}"

rule patient_risk:
    output: touch(sentinel("patient_risk"))
    input: "scripts/patient_group.py"
    shell: run_container("scripts/patient_group.py") + f" && touch {sentinel('patient_risk')}"

# ---- Aggregates ----
rule figure1:
    input: sentinel("celltype"), sentinel("pca")

rule figure2:
    input: sentinel("densities_immune"), sentinel("t_cell"), sentinel("myeloid")

rule figure3:
    input: sentinel("densities_stromal_epithelial"), sentinel("epithelial")

rule figure4:
    input: sentinel("microenvironment")

rule figure5:
    # NOTE: does not include patient.done (requires scripts/asd.R, not yet in repo)
    input: sentinel("patient_risk"), sentinel("pca_group")

rule run:
    input: sentinel("download")

rule all:
    input:
        sentinel("celltype"), sentinel("pca"),
        sentinel("densities_immune"), sentinel("t_cell"), sentinel("myeloid"),
        sentinel("densities_stromal_epithelial"), sentinel("epithelial"),
        sentinel("microenvironment"),
        sentinel("patient_risk"), sentinel("pca_group")

rule clean:
    shell: f"rm -rf {SENTINEL_DIR}"
