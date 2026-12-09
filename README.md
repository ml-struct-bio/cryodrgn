![pypi-downloads](https://img.shields.io/pypi/dm/cryodrgn?style=flat&label=PyPI%20Downloads&logo=pypi&logoColor=%233775A9&labelColor=%23FFF8EC)
![stable-release](https://img.shields.io/pypi/v/cryodrgn?style=flat&logo=pypi&logoColor=%233775A9&logoSize=auto&label=stable%20release&labelColor=%23FFF8EC)
![beta-release](https://img.shields.io/pypi/v/cryodrgn?pypiBaseUrl=https%3A%2F%2Ftest.pypi.org&style=flat&logo=pypi&logoColor=%233775A9&logoSize=auto&label=beta%20release&labelColor=%23FFF8EC)
![grading](https://img.shields.io/codefactor/grade/github/michal-g/cryodrgn-internal/main?style=flat&logo=codefactor&logoColor=%23F44A6A&logoSize=auto&label=CodeFactor%20Grade&labelColor=%23FFF8EC)
![ci-test](https://github.com/ml-struct-bio/cryodrgn/actions/workflows/tests.yml/badge.svg)

# :snowflake::dragon: cryoDRGN: Deep Reconstructing Generative Networks for cryo-EM and cryo-ET heterogeneous reconstruction

CryoDRGN is a neural network based algorithm for heterogeneous cryo-EM reconstruction. In particular, the method models
a *continuous* distribution over 3D structures by using a neural network based representation for the volume.
The package also provides *ab initio* reconstruction (cryoDRGN-AI), subtomogram analysis (cryoDRGN-ET),
and an interactive dashboard for exploring results.

This page is a quick start; our [user guide](https://ez-lab.gitbook.io/cryodrgn/) has the full documentation and tutorials.
Every command lists its options with `cryodrgn <command> -h`, and our
[command builder](https://ml-struct-bio.github.io/cryodrgn/) assembles commands in your browser.
For any feedback, questions, or bugs, please file a GitHub issue or start a GitHub discussion.

## What's new in version 4.3

* [NEW] `cryodrgn dashboard`: an interactive web app for exploring results, selecting particles,
and generating and viewing volumes along trajectories
* [NEW] [command builder page](https://ml-struct-bio.github.io/cryodrgn/) for assembling cryoDRGN commands in your browser
* [NEW] `cryodrgn_utils parse_warptools` to convert WarpTools `.star` files into cryoDRGN inputs
* [NEW in 4.3.2] *ab initio* subtomogram averaging with `cryodrgn abinit --subtomogram-averaging`
* [NEW in 4.3.2] support for Python 3.15

See our [release notes](https://github.com/ml-struct-bio/cryodrgn/releases) for all changes.

## Installation

We recommend installing cryoDRGN with `pip` in a clean conda environment; it supports Python 3.10 through 3.15:

```bash
conda create --name cryodrgn python=3.14
conda activate cryodrgn
pip install cryodrgn
```

To install our latest beta release instead, which is newer but less stable:

```bash
pip install -i https://test.pypi.org/simple/ --extra-index-url https://pypi.org/simple/ cryodrgn --pre
```

See the [installation guide](https://ez-lab.gitbook.io/cryodrgn/installation) for more details.

## Quick start: heterogeneous reconstruction with consensus poses

You will need the particles and consensus refinement of a RELION or cryoSPARC project, and an NVIDIA GPU. These steps
train a model on downsampled images, explore its latent space, and retrain on filtered particles at higher resolution.

### 1. Prepare the inputs

Downsample the particle images; we recommend D=128 for a first pass, and at most D=256:

```bash
cryodrgn downsample particles.star -D 128 -o particles.128.mrcs
```

Inputs can be `.mrcs`, `.star`, `.cs`, or `.txt` files (the latter listing `.mrcs` files). If the stacks named in a
`.star` or `.cs` file are not found, give the project folder, or the folder holding the stacks, with `--datadir`.

Next, extract the poses and CTF parameters of a consensus refinement into `.pkl` files:

```bash
# from a RELION .star file, such as the run_data.star of a Refine3D job
cryodrgn parse_star particles.star --poses pose.pkl --ctf ctf.pkl

# from a cryoSPARC homogeneous refinement
cryodrgn parse_pose_csparc cryosparc_P27_J3_005_particles.cs -o pose.pkl
cryodrgn parse_ctf_csparc cryosparc_P27_J3_005_particles.cs -o ctf.pkl
```

`parse_star` reads RELION 3.0 and 3.1+ files. The box size and pixel size are read from the file; if it lacks them
(RELION 3.0 files, some `.cs` files), give those of the refined images, not of the downsampled ones, with `-D` and
`--Apix` (`parse_pose_csparc` takes only `-D`). Translations are saved as a fraction of the box size, so the same
`pose.pkl` works at any box size. If a `.star` file lacks the voltage, spherical aberration, amplitude contrast or
phase shift, give it with `--kv`, `--cs`, `-w` or `--ps` (e.g. `--ps 0` for older files without `_rlnPhaseShift`).
For a cryoSPARC heterogeneous refinement or *ab initio* job, add `--hetrefine` or `--abinit` to `parse_pose_csparc`.

`parse_pose_star` and `parse_ctf_star` write only the poses or only the CTF parameters. The `.pkl` files and the
downsampled stack keep the particle order of the input file; if you filter that file later, parse it again
(or select particles with `--ind` instead).

### 2. (Optional) Check the poses and CTF parameters

A quick voxel-based backprojection checks that the poses and CTF parameters were parsed correctly:

```bash
cryodrgn backproject_voxel particles.128.mrcs --poses pose.pkl --ctf ctf.pkl \
                           -o backproject.128 --first 10000
```

The volume `backproject.128/backproject.mrc` (saved with half-maps and their FSC curve) should resemble the consensus
reconstruction; use more images if it is too noisy to interpret. If it does not resemble your structure, try
`--uninvert-data`, which flips the sign of the data as conventions differ between upstream tools; if that helps,
use it for training as well.

### 3. Train a model

```bash
cryodrgn train_vae particles.128.mrcs --poses pose.pkl --ctf ctf.pkl \
                   --zdim 8 -n 25 -o 00_cryodrgn128
```

`--ctf` can be left out only for phase-flipped images, and `--zdim` sets the dimension of the latent space (8 in our
tutorials). Common options include the number of epochs `-n` (default 20), the batch size `-b` (default 16),
`--ind` to train on a subset of the particles, and `--lazy` for datasets too large to fit in memory.

We recommend training on D=128 images first, to check the results and filter out junk particles, and then on
the full-resolution images (up to D=256; step 8). On one H100 GPU, an epoch of 100k particles takes about 2 min at
D=128 and 9 min at D=256. For very large datasets (>300k particles), start with a random subset
(`cryodrgn_utils select_random`).

After every epoch, training saves the model weights (`weights.N.pkl`) and the latent embeddings of the particles
(`z.N.pkl`, in input order); `config.yaml` records the run's settings. To train for longer, rerun with a larger `-n`
and `--load latest`. Doubling the epochs and checking whether the results change is a good test of convergence:

```bash
cryodrgn train_vae particles.128.mrcs --poses pose.pkl --ctf ctf.pkl \
                   --zdim 8 -n 50 -o 00_cryodrgn128 --load latest
```

`--multigpu` trains on all visible GPUs and helps most for D=256 images; it multiplies the batch size by the number
of GPUs, so training may need more epochs.
`--do-pose-sgd` refines the poses locally during training (beta; please contact us for recommended settings);
for global pose search or *ab initio* reconstruction, see our [cryoDRGN-AI](https://cryodrgnai.cs.princeton.edu/) method.

### 4. Analyze the results

When training ends, `train_vae` runs `cryodrgn analyze` on the final epoch (unless given `--no-analysis`).
You can run it again on any saved epoch, for example to generate more volumes:

```bash
cryodrgn analyze 00_cryodrgn128 25 --ksample 50
```

The results in `00_cryodrgn128/analyze.25/` include:

* PCA and UMAP plots of the latent embeddings
* volumes at the centers of k-means clusters of the latent space (`kmeans20/`, or `kmeans50/` after `--ksample 50`);
the clusters sample structures from different regions of the latent space rather than identify discrete states
* volumes along the first two principal components (`pc1/`, `pc2/`)
* Jupyter notebooks for further analysis, particle filtering, and figures

The volumes' pixel size is taken from the CTF parameters when possible (otherwise give `--Apix`);
options such as `--flip`, `--invert` and `--low-pass` post-process them.

### 5. (Optional) Generate volumes and trajectories

`cryodrgn eval_vol` generates volumes at a point of the latent space (`-z`), along a line (`--z-start`, `--z-end`,
`-n`), or at the points listed in a text file (`--zfile`); give the pixel size of the downsampled images with `--Apix`:

```bash
# a model trained with --zdim 8 on images downsampled from D=300 at 1.03 Å/px: 1.03 * 300 / 128 = 2.41 Å/px
cryodrgn eval_vol 00_cryodrgn128/weights.25.pkl -c 00_cryodrgn128/config.yaml \
                  -z 0 0 0 0 0 0 0 0 --Apix 2.41 -o vol.mrc
```

`cryodrgn pc_traversal`, `direct_traversal` and `graph_traversal` write such files for paths through the latent space,
e.g. a path through the particles' embeddings that connects the k-means centers
([guide](https://ez-lab.gitbook.io/cryodrgn/making-long-trajectories-with-cryodrgn-graph_traversal)):

```bash
cryodrgn graph_traversal 00_cryodrgn128/z.25.pkl -o z-path.txt \
                         --anchors 00_cryodrgn128/analyze.25/kmeans20/centers_ind.txt
cryodrgn eval_vol 00_cryodrgn128/weights.25.pkl -c 00_cryodrgn128/config.yaml \
                  --zfile z-path.txt --Apix 2.41 -o graph_traj/
```

The volumes can be played as a movie in [ChimeraX](https://www.cgl.ucsf.edu/chimerax).

### 6. Landscape analysis

`cryodrgn analyze_landscape` and `cryodrgn analyze_landscape_full` map the conformational landscape by comparing
a large sample of generated volumes directly; see the
[landscape analysis guide](https://ez-lab.gitbook.io/cryodrgn/cryodrgn-conformational-landscape-analysis).

### 7. Explore the results in the dashboard

```bash
cryodrgn dashboard 00_cryodrgn128
```

This opens an interactive web app in your browser with:

* a particle explorer to plot particles by their latent coordinates, UMAP embedding or other covariates, view their
images, and lasso-select particles to save as an index `.pkl` file for `--ind`
* pair plots and a 3D view of the latent space, and views of `analyze_landscape` results
* a trajectory creator to draw paths through the latent space and view the volumes along them (requires a GPU)

It prints a link that includes an access token; on a remote cluster node, forward the port it reports
(e.g. `ssh -L 5050:localhost:5050 <node>`) and open the link locally. To render volumes with ChimeraX, set `CHIMERAX_PATH`.

### 8. Filter particles and train at higher resolution

Save a selection of particles from the dashboard, `cryodrgn filter` or the `cryoDRGN_filtering.ipynb` notebook.
Its indices refer to the full particle stack, so `--ind` takes it with the same poses and CTF parameters:

```bash
cryodrgn downsample particles.star -D 256 -o particles.256.mrcs
cryodrgn train_vae particles.256.mrcs --poses pose.pkl --ctf ctf.pkl --ind selected.pkl \
                   --zdim 8 -n 25 -o 01_cryodrgn256
```

`cryodrgn_utils filter_star particles.star --ind selected.pkl -o selected.star` takes the selection back to RELION.

## *Ab initio* reconstruction with cryoDRGN-AI

`cryodrgn abinit` reconstructs volumes from the particles and CTF parameters without input poses:

```bash
# heterogeneous reconstruction with an 8-dimensional latent space
cryodrgn abinit particles.128.mrcs --ctf ctf.pkl --zdim 8 -o 02_abinit

# homogeneous reconstruction
cryodrgn abinit particles.128.mrcs --ctf ctf.pkl --zdim 0 -o 03_abinit_homo
```

Each checkpoint saves the model weights, the estimated poses (`pose.N.pkl`), the latent embeddings (`z.N.pkl`),
and a volume (`reconstruct.N.mrc`). The final epoch is analyzed when training ends, and `cryodrgn analyze`, `eval_vol`
and `dashboard` work on the outputs as for `train_vae`.
See the [cryoDRGN-AI guide](https://ez-lab.gitbook.io/cryodrgn/cryodrgn-ai-ab-initio-reconstruction) and
[paper](https://cryodrgnai.cs.princeton.edu/) for details.
The earlier cryoDRGN2 methods remain available as `cryodrgn abinit_het_old` and `cryodrgn abinit_homo_old`.

## Subtomogram analysis with cryoDRGN-ET

CryoDRGN-ET trains on the tilt images of each particle. WarpTools or RELION 5 outputs are first converted to a `.star`
file of 2D tilt images with `cryodrgn_utils parse_warptools` or `cryodrgn_utils parse_relion`; poses and CTF parameters
are then parsed as above:

```bash
cryodrgn_utils parse_warptools -t tomograms.star -p particles.star --tilt-dim 5760 4092 -o particles_2d.star
cryodrgn parse_star particles_2d.star --poses pose.pkl --ctf ctf.pkl
```

For tilt series, `train_vae` takes `--encode-mode tilt` and `backproject_voxel` takes `--tilt`, along with the
electron dose per tilt image (`--dose-per-tilt`):

```bash
cryodrgn train_vae particles_2d.star --datadir particleseries/ --poses pose.pkl --ctf ctf.pkl \
                   --encode-mode tilt --dose-per-tilt 2.93 --zdim 8 -n 50 -o 04_cryodrgn_et
```

New in 4.3.2, `cryodrgn abinit --subtomogram-averaging` reconstructs tilt series *ab initio*; it also needs
`--dose-per-tilt` and `--angle-per-tilt`.
See the [cryoDRGN-ET guide](https://ez-lab.gitbook.io/cryodrgn/cryodrgn-et-subtomogram-analysis) for more.

## Other tools

`cryodrgn_utils` provides further utilities, for example to filter `.star`, `.cs`, `.mrcs` and `.pkl` files by particle
indices, write `.star` and `.cs` files, compute FSCs and masks, and make movies of volumes;
run `cryodrgn_utils -h` for the full list.

## References

For a complete description of the method, see:

* CryoDRGN: reconstruction of heterogeneous cryo-EM structures using neural networks.
Ellen D. Zhong, Tristan Bepler, Bonnie Berger*, Joseph H Davis*.
*Nature Methods*, 2021, https://doi.org/10.1038/s41592-020-01049-4 [pdf](https://ezlab.princeton.edu/assets/pdf/2021_cryodrgn_nature_methods.pdf)

For subtomogram analysis (cryoDRGN-ET) and *ab initio* reconstruction (cryoDRGN-AI), see:

* CryoDRGN-ET: deep reconstructing generative networks for visualizing dynamic biomolecules inside cells.
Ramya Rangan*, Ryan Feathers*, Sagar Khavnekar, Adam Lerer, Jake Johnston, Ron Kelley, Martin Obr, Abhay Kotecha, and Ellen D. Zhong.
*Nature Methods*, 2024, https://doi.org/10.1038/s41592-024-02340-4 [pdf](https://ezlab.cs.princeton.edu/assets/pdf/2024_cryodrgnet.pdf)
* CryoDRGN-AI: neural ab initio reconstruction of challenging cryo-EM and cryo-ET datasets.
Axel Levy, Rishwanth Raghu, Ryan Feathers, Michal Grzadkowski, Frederic Poitevin, Jake D. Johnston, Francesca Vallese,
Oliver B. Clarke, Gordon Wetzstein, and Ellen D. Zhong.
*Nature Methods*, 2025, https://doi.org/10.1038/s41592-025-02720-4

Preliminary versions of cryoDRGN and of its *ab initio* reconstruction, and a protocol for analyzing the
EMPIAR-10076 assembling ribosome dataset:

* Reconstructing continuous distributions of protein structure from cryo-EM images.
Ellen D. Zhong, Tristan Bepler, Joseph H. Davis*, Bonnie Berger*.
ICLR 2020, Spotlight, https://arxiv.org/abs/1909.05215
* CryoDRGN2: Ab Initio Neural Reconstruction of 3D Protein Structures From Real Cryo-EM Images.
Ellen D. Zhong, Adam Lerer, Joseph H Davis, and Bonnie Berger.
International Conference on Computer Vision (ICCV) 2021, [paper](https://openaccess.thecvf.com/content/ICCV2021/papers/Zhong_CryoDRGN2_Ab_Initio_Neural_Reconstruction_of_3D_Protein_Structures_From_ICCV_2021_paper.pdf)
* Uncovering structural ensembles from single particle cryo-EM data using cryoDRGN.
Laurel Kinman, Barrett Powell, Ellen D. Zhong*, Bonnie Berger*, Joseph H Davis*.
*Nature Protocols*, 2023, https://doi.org/10.1038/s41596-022-00763-x
