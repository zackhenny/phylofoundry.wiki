# Installation & HPC Deployment

---

## Option A: Conda (Recommended)

Conda provides a fully isolated, reproducible software environment.

```bash
# 1. Clone the repository
git clone https://github.com/yourusername/phylofoundry.git
cd phylofoundry

# 2. Create the Conda environment (installs HMMER, MAFFT, ClipKit, IQ-TREE, etc.)
conda env create -f environment.yml

# 3. Activate
conda activate phylofoundry

# 4. Install PhyloFoundry in editable mode
pip install -e .

# 5. Verify
phylofoundry --help
```

### `environment.yml` Highlights

The Conda environment installs:

| Package | Source | Version |
|---------|--------|---------|
| Python ≥3.10 | conda-forge | — |
| `hmmer` | bioconda | ≥3.3 |
| `mafft` | bioconda | — |
| `clipkit` | bioconda | — |
| `iqtree` | bioconda | ≥2.0 |
| `diamond` | bioconda | — |
| `scikit-bio` | conda-forge | — |
| `biopython` | conda-forge | — |
| `pandas` | conda-forge | — |
| `numpy` | conda-forge | — |
| `scikit-learn` | conda-forge | — |
| `umap-learn` | conda-forge | — |
| `clinker-vis` | pip | — |

Optional (GPU embeddings):
- `pytorch` with CUDA — install separately following [pytorch.org](https://pytorch.org/) and your CUDA version
- `fair-esm` — install with `pip install fair-esm`

### Optional Extras (via `pip install phylofoundry[...]`)

PhyloFoundry uses optional dependency groups defined in `pyproject.toml`:

| Extras Group | Command | Packages |
|-------------|---------|----------|
| `[all]` | `pip install -e ".[all]"` | Everything: scikit-bio, scikit-learn, umap-learn, torch, transformers, fair-esm, biopython, clinker-vis, pygenomeviz, matplotlib, scipy |
| `[embed]` | `pip install -e ".[embed]"` | Embedding stack: scikit-learn, umap-learn, matplotlib, scipy, torch, transformers, fair-esm |
| `[post]` | `pip install -e ".[post]"` | Post-processing: scikit-bio |
| `[synteny]` | `pip install -e ".[synteny]"` | Synteny: clinker-vis, pygenomeviz, biopython, matplotlib |
| `[attention]` | `pip install -e ".[attention]"` | HA LoC method: **pwlf**, scipy. Required for `ha.method: "loc"` |
| `[review]` | `pip install -e ".[review]"` | Interactive curation: streamlit, bqplot |
| `[test]` | `pip install -e ".[test]"` | Testing: pytest |

---

## Option B: Docker

The Dockerfile bundles all dependencies into a container:

```bash
# Build image
docker build -t phylofoundry:latest .

# Basic run
docker run --rm \
  -v $(pwd)/data:/data \
  -v $(pwd)/results:/results \
  phylofoundry:latest \
  --inputs.faa_dir /data/proteomes \
  --inputs.hmm_input /data/markers \
  --output.outdir /results

# With GPU (requires NVIDIA Docker runtime)
docker run --rm --gpus all \
  -v $(pwd)/data:/data \
  -v $(pwd)/results:/results \
  phylofoundry:latest \
  --config /data/config.json
```

**Important**: Mount data directories with `-v {host_path}:{container_path}`. Paths in your config.json must use the **container paths** (e.g., `/data/proteomes`, not `./proteomes`).

---

## Option C: Apptainer / Singularity (HPC)

Most HPC systems prohibit Docker (security) but allow **Apptainer** (formerly Singularity), which runs containers as the user.

### Building the Container

**Method 1: From Docker Daemon (local build)**
```bash
# Build docker image first
docker build -t phylofoundry:latest .

# Save to tarball
docker save phylofoundry:latest -o phylofoundry.tar

# Transfer to HPC and build SIF
scp phylofoundry.tar user@hpc:/home/user/
ssh user@hpc
apptainer build phylofoundry.sif docker-archive://phylofoundry.tar
```

**Method 2: Pull from registry (if image is pushed)**
```bash
apptainer build phylofoundry.sif docker://your-registry/phylofoundry:latest
```

### Running on Slurm HPC

Example Slurm submission script:

```bash
#!/bin/bash
#SBATCH --job-name=phylofoundry
#SBATCH --cpus-per-task=32
#SBATCH --mem=128G
#SBATCH --time=24:00:00
#SBATCH --output=phylofoundry_%j.log
#SBATCH --partition=compute

# Load Apptainer module (name varies by HPC)
module load apptainer/1.2.0

# Run pipeline
apptainer run \
  --bind /scratch/$USER/project:/project \
  /home/$USER/phylofoundry.sif \
  --config /project/config.json \
  --resources.cpu $SLURM_CPUS_PER_TASK
```

### Path Binding

Apptainer requires explicit directory binding to make host paths accessible:

```bash
# Single bind (container path same as host path)
apptainer run --bind /scratch/user/data phylofoundry.sif ...

# Multiple binds with remapping
apptainer run \
  --bind /scratch/user/proteomes:/data/proteomes \
  --bind /scratch/user/hmms:/data/hmms \
  --bind /scratch/user/results:/results \
  phylofoundry.sif \
  --inputs.faa_dir /data/proteomes \
  --inputs.hmm_input /data/hmms \
  --output.outdir /results
```

### GPU on HPC

For the `embed` step with GPU acceleration:

```bash
#SBATCH --gres=gpu:1
#SBATCH --partition=gpu

apptainer run --nv \   # --nv exposes host NVIDIA drivers to container
  --bind /scratch/$USER:/scratch/$USER \
  phylofoundry.sif \
  --config config.json \
  --workflow.start_at embed \
  --workflow.stop_after embed
```

The `--nv` flag automatically exposes CUDA libraries from the host system to the container.

---

## CPU Auto-Detection (Slurm)

PhyloFoundry reads `$SLURM_CPUS_PER_TASK` automatically if `resources.cpu` is not explicitly set in the config. This means on Slurm you can simply set `#SBATCH --cpus-per-task=N` and PhyloFoundry will use N threads without any config change.

---

## Manual Installation (Advanced)

If Conda is not available, install tools manually and add to `$PATH`:

```bash
# HMMER
wget http://eddylab.org/software/hmmer/hmmer.tar.gz
tar xzf hmmer.tar.gz && cd hmmer-3.3.2 && ./configure && make && sudo make install

# MAFFT
conda install -c bioconda mafft
# OR (manual):
wget https://mafft.cbrc.jp/alignment/software/mafft-7.490-without-extensions-src.tgz
tar xzf mafft*.tgz && cd mafft*/core && make && sudo make install

# ClipKit
pip install clipkit

# IQ-TREE — download binary from iqtree.org
wget https://github.com/Cibiv/IQ-TREE/releases/download/v2.2.5/iqtree-2.2.5-Linux.tar.gz

# PAL2NAL (Perl script)
wget http://www.bork.embl.de/pal2nal/distribution/pal2nal.v14.tar.gz
tar xzf pal2nal.v14.tar.gz && export PATH=$PATH:$(pwd)/pal2nal.v14

# HyPhy
conda install -c bioconda hyphy

# PhyloFoundry Python package
pip install -e /path/to/phylofoundry
```

---

## Verifying Installation

```bash
# Check all external tools are on PATH
which hmmscan hmmsearch hmmbuild
which mafft
which clipkit
which iqtree
which diamond

# Check Python dependencies
python -c "import pandas, numpy, sklearn, Bio, skbio; print('All OK')"

# Optional: Check ESM
python -c "import esm; print('ESM available')"

# Optional: Check UMAP
python -c "import umap; print('UMAP available')"

# Test run with minimal data
phylofoundry --help
phylofoundry --dump_default_config

# Optional: You can place pfam_scan.py in the project tree via Github:
# https://github.com/aziele/pfam_scan
```
