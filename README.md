# Milky Way kinematic-distance mapping

English | [日本語](README.ja.md)

The Jupyter and command-line workflows make a molecular-gas map from observed
CO, measure kinematic-distance errors in a simulation, and reconstruct a
bar-informed kinematic-distance (BIKD) map averaged over Galactic bar models.
The separate [H I workflow](#exploratory-h-i-bikd-map) applies the same
distance-inference method to LAB 21 cm observations.
Each reconstruction writes a PDF, a PNG, an NPZ of the numerical arrays, and a JSON
record of the configuration, input paths, and software versions.
[Published figure references](#published-figure-references)

## 1. Choose a notebook

| What you want to do | Notebook | Inputs to obtain separately |
| --- | --- | --- |
| Make a face-on molecular-gas map from observed CO and a rotation curve | [Milky Way molecular gas map from CO kinematic distances](notebooks/observed_co_kd_map.ipynb) | Full-Galaxy CO cube (1.37 GB after extraction) |
| Measure distance errors against known particle positions in a simulation, on the face-on map and in longitude–velocity space | [Axisymmetric kinematic-distance errors in the Galactic plane and longitude–velocity space](notebooks/axisymmetric_kd_distance_errors_lv.ipynb) | One high-resolution ASURA gas snapshot (1.30 GB after extraction) |
| Make a CO BIKD map and radial profile and compare the map with maser-parallax spiral-arm loci | [Model-averaged bar-informed kinematic-distance map](notebooks/bikd_co_map.ipynb) | Full-Galaxy CO cube and 30 ASURA gas snapshots (14.57 GB total after extraction) |
| Make an exploratory atomic-hydrogen BIKD map | [Milky Way atomic hydrogen map from bar-informed kinematic distances](notebooks/bikd_hi_map.ipynb) | LAB `lab2.fit` cube and the same 30 ASURA gas snapshots |
| Compare molecular and atomic hydrogen with published radial profiles | [Compare molecular and atomic hydrogen in the Milky Way](notebooks/bikd_compare_co_hi.ipynb) | Saved NPZ and JSON files from the CO and H I BIKD notebooks |

The repository includes both rotation-curve tables and the GC20 potential
files in [rotation_curves/](rotation_curves/) and [potentials/](potentials/).
The [input manifest](inputs.sha256.json) lists the expected paths, byte sizes,
and SHA-256 digests for each input. Cite the model and potential software
when using them.
[Baba (2025)](https://doi.org/10.3847/1538-4357/adf2a3) and
[AGAMA](https://doi.org/10.1093/mnras/sty2672).

### Distance distributions for a source

Use Galactic longitude in degrees and radial velocity in the LSR frame in km/s.
Run these commands from the repository root with the project Python environment.

```sh
# Error distribution for a distance adopted in an observational catalogue.
python -m mw_kd.distance_query kd --l-deg -27 --v-lsr-kms -77.5 \
  --d-kd-kpc 9.85 --output outputs/source_kd.json

# Use the far solution of the calibration rotation curve at a measured latitude.
python -m mw_kd.distance_query kd --l-deg -27 --b-deg 0.5 --v-lsr-kms -77.5 \
  --branch far --output outputs/source_kd_far.json

# Distance posterior using the CO or H I notebook's model settings.
python -m mw_kd.distance_query bikd --tracer co --l-deg 12 --v-lsr-kms 85 \
  --snapshot-root data/snapshots --workers 4 --output outputs/source_bikd_co.json
python -m mw_kd.distance_query bikd --tracer hi --l-deg 12 --v-lsr-kms 85 \
  --snapshot-root data/snapshots --workers 4 --output outputs/source_bikd_hi.json
```

**KD errors.** The [reference lookup](reference_distributions/fig5_kd_lookup.npz)
stores the SPH-mass distribution of true distance in $1^\circ \times 5$ km/s
longitude–velocity bins from the Baba (2026a) Fig. 5 simulation. It uses
$|b|<1^\circ$ and the original gas cuts, including $|z|<0.1$ kpc. The calibrated
footprint is $-60.5^\circ\leq\ell<60.5^\circ$ and $-350\leq v_{\rm LSR}<350$ km/s.
By default a bin must contain at least 30 particles. The bundled lookup includes
the rotation curve and can be queried with the standard Python dependencies.
Use `--lookup` with an NPZ from the [longitude–velocity notebook](notebooks/axisymmetric_kd_distance_errors_lv.ipynb)
to query a different run.

For an adopted $d_{\rm KD}$, the JSON gives aligned true-distance intervals,
signed error intervals $d_{\rm KD}-d_{\rm true}$ in kpc, fractional error
intervals $(d_{\rm KD}-d_{\rm true})/d_{\rm true}$, and their probability
masses. The masses sum to one. The 16th, 50th and 84th percentiles assume
uniform true distance within each histogram interval before transformation.
`null` at an upper fractional-error edge denotes an unbounded interval.
Choose a catalogue distance or a circular branch explicitly. The branch option
requires two distinct circular solutions and uses $b=0^\circ$ when latitude is
omitted. Both branch choices transform the same latitude-marginal true-distance
distribution. The probabilities describe the selected simulated gas mass.

**BIKD distances.** The two BIKD notebooks include a point-query section using
their respective model settings. The query uses the 30 Fig. 8(c) simulation
snapshots and averages the 150 normalized model posteriors with equal weights.
It needs only the simulations and source coordinates. If latitude is omitted,
the query evaluates the midplane. A supplied $|b|<1^\circ$ projects the same
planar velocity field along the measured sightline. The output contains
`distance_kpc`, `distance_edges_kpc`, and `probability_per_bin`. Divide by the
bin widths for a density in kpc$^{-1}$. `fallback_model_fraction` reports the
share of models using circular fallback along the entire sightline, and
`fallback_probability` is the posterior mass assigned to fallback distances.
`model_parameters` lists the bar pattern speed (km/s/kpc), bar angle (degrees),
and snapshot time (Myr) for each model. The command uses the corresponding
notebook's default preset. Use `--config` to select a different preset. [CO notebook](notebooks/bikd_co_map.ipynb) · [H I notebook](notebooks/bikd_hi_map.ipynb)

For catalogue work, `mw_kd.kd_error_query.KDErrorLookup(path).query(...)`
reuses a loaded KD lookup. `mw_kd.bikd_distance_query.query(...)` accepts
broadcastable longitude, LSR velocity and latitude arrays and appends the
distance axis to the resulting probability array.

## 2. Get and place the inputs

Clone the repository or download and extract its source ZIP from GitHub.
Run the examples below in the directory containing this README. The
commands use a Linux or macOS shell.

The observed CO KD map and the BIKD model ensemble map both use the
moment-masked **Full Galaxy Cube**. Download and extract it to
`data/COGAL_all_mom.fits`.
[Download COGAL_all_mom.fits.gz](https://lweb.cfa.harvard.edu/rtdc/CO/download/COGAL_all_mom.fits.gz) ·
[Dame et al. survey page](https://lweb.cfa.harvard.edu/rtdc/CO/CompositeSurveys/)

```sh
mkdir -p data
curl --fail --location https://lweb.cfa.harvard.edu/rtdc/CO/download/COGAL_all_mom.fits.gz \
  --output data/COGAL_all_mom.fits.gz
gzip -dk data/COGAL_all_mom.fits.gz
```

The axisymmetric KD error analysis and the BIKD model ensemble use the ASURA
gas snapshot archives below. Download the archives and `SHA256SUMS` from the
[simulation data release](https://github.com/babajn/mw-bar-informed-gas-mapping/releases/tag/simulation-data-v1.0.0).
If the archives are unavailable, request the
relevant exports from the paper's author and include the notebook name and a
link to this repository.
[Contact Junichi Baba](mailto:junichi.baba@sci.kagoshima-u.ac.jp)

Each BIKD archive holds one snapshot, so you can download only the pattern
speeds and times you need. The single snapshot for the KD error analysis is
larger and is stored as three parts of one gzip-compressed tar archive.

| Analysis | Files at the download location | Download size |
| --- | --- | --- |
| Axisymmetric KD distance errors | `fig5-snapshot.tar.gz.part-00` to `part-02` | 0.57 GB in total |
| BIKD ensemble | `fig8c-omega-<OMEGA>-id<ID>.tar.gz` (30 files) | 0.16 GB each, 4.8 GB in total |
| Archive checksums | `SHA256SUMS` | 3 KB |

In the BIKD file names, `<OMEGA>` is the pattern speed, one of `32.5`, `35.0`,
`37.5`, `40.0` and `42.5` km/s/kpc, and `<ID>` is the
snapshot, one of `0201`, `0221`, `0241`, `0261`, `0281` and `0301`.

To download the three parts for the axisymmetric KD error analysis, run the
following from the repository root.

```sh
(
  set -e
  mkdir -p data
  cd data
  base=https://github.com/babajn/mw-bar-informed-gas-mapping/releases/download/simulation-data-v1.0.0
  for part in 00 01 02; do
    curl --fail --location -O "$base/fig5-snapshot.tar.gz.part-$part"
  done
  curl --fail --location -O "$base/SHA256SUMS"
)
```

To download all 30 BIKD snapshots, run the following.

```sh
(
  set -e
  mkdir -p data
  cd data
  base=https://github.com/babajn/mw-bar-informed-gas-mapping/releases/download/simulation-data-v1.0.0
  for omega in 32.5 35.0 37.5 40.0 42.5; do
    for id in 0201 0221 0241 0261 0281 0301; do
      curl --fail --location -O "$base/fig8c-omega-$omega-id$id.tar.gz"
    done
  done
  curl --fail --location -O "$base/SHA256SUMS"
)
```

For a subset, edit the pattern-speed and snapshot ID lists in this example.

```sh
(
  set -e
  mkdir -p data
  cd data
  base=https://github.com/babajn/mw-bar-informed-gas-mapping/releases/download/simulation-data-v1.0.0
  for omega in 37.5; do
    for id in 0201 0241; do
      curl --fail --location -O "$base/fig8c-omega-$omega-id$id.tar.gz"
    done
  done
  curl --fail --location -O "$base/SHA256SUMS"
)
```

Save the files and `SHA256SUMS` under `data/`. To check every file you
downloaded before extracting, use the command for your system. The
`--ignore-missing` option skips entries for files you did not download.

```sh
(cd data && sha256sum --ignore-missing -c SHA256SUMS)   # Linux
(cd data && shasum -a 256 --ignore-missing -c SHA256SUMS)   # macOS
```

The notebook's input check verifies the extracted files against the repository
[input manifest](inputs.sha256.json).

```sh
mkdir -p data/snapshots

# Axisymmetric KD distance errors: join the three parts and extract
cat data/fig5-snapshot.tar.gz.part-0[0-2] | tar -xzf - -C data/snapshots

# BIKD model ensemble map
for archive in data/fig8c-omega-*.tar.gz; do
  tar -xzf "$archive" -C data/snapshots
done
```

The snapshot root is the parent of the `out_runGK_*` directories. Preserve
those directory names and their `out/` subdirectories when copying or
linking individual files. The example shows the snapshot used for the KD
error analysis and one of the 30 snapshots in the BIKD ensemble.

```text
data/
├── COGAL_all_mom.fits
└── snapshots/
    ├── out_runGK_sg_B25LightE19GC20_smbh_hr/out/MilkyWayGasPA25FileID0251.dat
    └── out_runGK_B25LightE19GC20_smbh_Wp32.5/out/MilkyWayGasPA25FileID0201.dat
```

The snapshot exports have no header. Columns 1–3 are positions in kpc, 4–6
are velocities in km/s, 10 is mass in solar masses, 11 is number density in
cm⁻³, and 12 is temperature in K. The notebooks also accept existing files
outside the repository. Set `co_cube` or `snapshot_root` in the first code
cell to the corresponding absolute path.

## 3. Set up Python and AGAMA

Use Python 3.11 or later. The checked Python version is 3.12. From the
repository root, create and activate a virtual environment, then install
the notebook and numerical dependencies. On Debian or Ubuntu, install
the `python3-venv` package if the system Python lacks `venv`.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt jupyterlab setuptools wheel
```

Install AGAMA in that environment. The KD error analysis uses it to evaluate
the axisymmetric potential. The observed CO and BIKD maps use it for the
stellar-density contours. For a source build with the tested commit, install a C++ compiler,
`make`, Python headers, and GSL development headers and libraries (for example
`build-essential`, `python3-dev`, and `libgsl-dev` on Debian or Ubuntu
when using the distribution's Python). Download the pinned source and
extract it outside the repository.
[AGAMA source for the tested commit](https://github.com/GalacticDynamics-Oxford/Agama/archive/f302756b8af2b763db58e278e30478517dc8eea3.tar.gz) ·
[AGAMA installation documentation](https://github.com/GalacticDynamics-Oxford/Agama/blob/f302756b8af2b763db58e278e30478517dc8eea3/INSTALL)

Keep the repository's virtual environment active and run the build from
the extracted AGAMA directory containing `setup.py`. You may answer `n`
when asked about optional libraries such as Eigen, CVXOPT, and UNSIO. GSL
is required. If the build cannot find it, install GSL before continuing.
For GSL installed outside standard compiler paths, set the corresponding
include and library directories in `CPATH` and `LIBRARY_PATH`, or install
GSL in the active conda environment. The pinned source uses a serial build.

```sh
cd /path/to/extracted/Agama
MAKEFLAGS=-j1 python setup.py bdist_wheel
python -m pip install dist/agama-*.whl
python -c 'import agama; print(agama.__file__)'
```

The original checked run used AGAMA commit
`f302756b8af2b763db58e278e30478517dc8eea3` with GSL 2.8, Python
3.12.11, NumPy 2.0.2, SciPy 1.18.1, Astropy 8.0.2, and Matplotlib 3.10.6.
Those numerical package versions are pinned in
[requirements-lock.txt](requirements-lock.txt). The interactive 3D KD error
figure uses Plotly, which `requirements.txt` installs. The checked run used
Plotly 7.2.0.

## 4. Check the inputs and run in Jupyter

Return to the repository root. With the environment active, start
JupyterLab.

```sh
python -m jupyterlab
```

To [compare CO and H I](#compare-molecular-and-atomic-hydrogen), run all cells
once the two BIKD reconstructions have saved their files. For a reconstruction
notebook, follow these steps.

1. Open the chosen notebook in `notebooks/`. Use the environment's Python
   kernel. The first code cell displays the kernel and calculation Python
   paths. The calculation uses the repository's `.venv` when present. If you
   installed AGAMA in another environment, set `python_executable` in that
   cell to that environment's Python.
2. Run all cells with the initial settings, `verify_inputs = True` and
   `run_reconstruction = False`. Each verified input is reported as `OK`.
   A successful check ends with an input-check message. The console reports
   missing paths and differences from the manifest.
3. Set `run_reconstruction = True` and run all cells again. You can set
   `verify_inputs = False` after verifying the files. For the observed
   CO map, select `rotation_curve = "sofue2017"` (paper setting) or
   `"baba2025"` in the first code cell. The first BIKD ensemble run computes
   150 models. On a memory-limited machine set `workers = 1` in the
   simulation notebooks.
4. The result cells display the maps and load the main NPZ arrays into `data`.
   The longitude–velocity notebook also loads its additional NPZ into `lv_data`.
   Its final cell displays the interactive 3D figure and saves a standalone
   `kd_errors_3d.html`. The PDF, PNG, NPZ, JSON, and HTML outputs are saved
   under `outputs/`. To view saved results, use
   `verify_inputs = False` and `run_reconstruction = False`.

| Notebook | Output filename without extension |
| --- | --- |
| Observed CO KD map | `observed_co_kd_map_sofue2017` or `observed_co_kd_map_baba2025` |
| Axisymmetric KD distance errors | `axisymmetric_kd_distance_errors_lv/axisymmetric_kd_distance_errors` |
| Axisymmetric KD errors in longitude–velocity space | `axisymmetric_kd_distance_errors_lv/axisymmetric_kd_distance_errors_lv` (NPZ) and `axisymmetric_kd_distance_errors_lv/kd_errors_3d` (HTML) |
| BIKD model ensemble map | `bikd_model_ensemble_map` |
| CO BIKD map with Reid et al. (2019) spiral-arm loci (notebook default) | `bikd_model_ensemble_map_reid2019` (PDF and PNG) |
| H I BIKD map, extended height (notebook default) | `hi_cut_sensitivity/wide_height/bikd_hi_map` |
| H I BIKD map, baseline | `bikd_hi_map` |

### Command line

```sh
# Observed CO KD map
python -m mw_kd fig1 --co-cube data/COGAL_all_mom.fits --rotation-curve sofue2017
python -m mw_kd fig1 --co-cube data/COGAL_all_mom.fits --rotation-curve baba2025

# Axisymmetric KD distance errors
python -m mw_kd fig5 --snapshot-root data/snapshots --workers 3

# BIKD model ensemble map
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python -m mw_kd fig8c \
  --snapshot-root data/snapshots \
  --co-cube data/COGAL_all_mom.fits \
  --workers 4
```

Append `--verify-inputs` to any command to check the exact input digests
without calculating the figure. The default output location is `outputs/`.
The command line uses the same output filenames as the notebooks.
The BIKD ensemble calculates its 150 maps in batches of five angles per
snapshot. The cache in `outputs/.cache/<key>/` keeps the completed batches
and an `inputs.json` record of their SHA-256 digests. Moving or copying
the same inputs preserves reuse. Keep the archive directory names and the
relative paths inside the snapshot root. The config, relevant computation code
and input contents determine the cache key. A complete ensemble cache occupies
about 265 MiB. The CLI hashes input bytes even on warm runs. The output JSON
records input paths, SHA-256 digests, and the AGAMA version.

To remove stale entries, append `--clear-cache` to a BIKD calculation with
the desired `--output` directory. This keeps the cache for the requested
run and deletes recognized obsolete entries in that directory. Stop older
versions sharing the same output directory before clearing their caches.
Run the unit checks with `python -m unittest discover -s tests -v`.

## Using another CO(1–0) survey

Use a three-dimensional position–position–velocity cube in the primary FITS
image. The readers expect a regular Galactic CAR grid, with velocity,
longitude, and latitude as FITS axes 1, 2, and 3. Use radio velocities in the
kinematic local standard of rest (LSRK) and specify `m/s` or `km/s` in the
header. For a legacy cube that lacks a reference-frame keyword, confirm the frame
from the survey documentation. Use main-beam brightness temperature in K.
The conversion uses the CO(1–0) factor `x_co_cm2_k_kms`.

Normalize a cube in a different FITS axis order before pointing the notebook
at it. The converter accepts `VELO-LSR` or `VRAD` velocity axes and
brightness labels such as `K (Tmb)`. To convert an antenna-temperature
cube labeled `T_A*`, you must supply `--main-beam-efficiency` with the
survey's calibration value. The reconstruction readers reject labeled
antenna temperatures. The converter treats `K` and `K (Tmb)` as already
corrected. If the survey uses one of those labels for antenna temperature,
confirm the calibration and use `--force-main-beam-efficiency` together with
the efficiency value.

```sh
python -m mw_kd.prepare_cube survey.fits data/survey_co.fits
```

The converter reorders the pixels, normalizes header units, and writes a new
FITS file. It loads the cube into memory. Convert other velocity frames to
LSRK with the survey's reference-frame information before reconstructing.
The converter warns about an explicit different frame and preserves it for
validation by the reconstruction. Regrid rotated, sheared or non-CAR images
before conversion. Apply the survey's emission mask or noise threshold.
Use NaN for unobserved samples and finite zero for observed samples with
no detectable emission.

Set `co_cube` to the normalized file, `verify_inputs = False`,
and `run_reconstruction = True`. The manifest verifies the paper inputs.
Use a separate `output_dir` to keep the new survey's results. Review
`sigma_inst_kms` for its spectral resolution.

To apply the following BIKD options, add them to a copy of the BIKD
configuration and point the notebook's `config_path` or the CLI's `--config`
at the copy.

| Key | Archived default | Optional setting |
| --- | --- | --- |
| `empty_observed_pixels` | `"nan"` | `"zero"` adds covered area for sightlines with finite samples inside the latitude slab, including those with zero emission. The NPZ gains a model-independent `observed_mask`. |
| `footprint_update` | `"archived"` reproduces the original NumPy indexed `+=` update, which keeps the last contribution within one update if bins share a pixel. | `"accumulate"` adds all contributions. Use this mode when every projected contribution should count in a new analysis. |

With `"zero"` enabled, gray in the BIKD map indicates locations without a
covered ensemble estimate. Observed cells with zero density appear at the
bottom of the plotted color scale before display smoothing.

In a partial survey, the radial curve is an average over the observed
azimuths in each radial bin. In the archived default, it averages cells
with finite reconstructed density, which can give a higher mean when
empty cells drop out. Read `models_per_pixel` and, when available,
`observed_mask` before comparing radial bins. The
`radial_profiles_msun_pc2` array contains the individual models' profiles
in the order recorded by `model_parameters` (pattern speed, bar angle,
snapshot time).

## Exploratory H I BIKD map

This H I application is unpublished and unreviewed and is outside the
scope of Baba (2026a,b). The closed-loop test with synthetic observations in
Baba (2026b, Section 3) has yet to be performed for H I. The 6 km/s added
linewidth is illustrative, and features such as the central bar-like
structure may reflect the assumed velocity field. [Baba (2026b)](https://doi.org/10.1093/pasj/psag045)

The [H I notebook](notebooks/bikd_hi_map.ipynb) uses the two-channel-averaged
LAB 21 cm cube `lab2.fit` from the Leiden/Argentine/Bonn survey. Place it at
`data/lab2.fit`. The notebook reorders its Galactic longitude, latitude,
and velocity axes to the layout used by the solver. The normalized FITS file
is about 463 MB. To run the two steps with the notebook's extended-height
preset from the command line, use:

```sh
python -m mw_kd.prepare_cube data/lab2.fit data/lab_hi_lsrk.fits
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python -m mw_kd bikd-hi \
  --hi-cube data/lab_hi_lsrk.fits --snapshot-root data/snapshots --workers 4 \
  --config configs/bikd_hi_extended_height.toml \
  --output outputs/hi_cut_sensitivity/wide_height
```

The LAB cube is available in the CDS archive. The tested raw `lab2.fit`
has SHA-256 `d048db0ed9f794f5b3b37233642c0546cd2ed79ed8f55f1638121d980b966344`.
Its latitude and longitude spacing is 0.5 degrees and its velocity-channel
spacing is 2.061 km/s. The reconstruction uses only one copy of the
longitude grid's duplicate endpoint.
The optional `--verify-inputs` checks the original LAB cube and simulation
inputs against the manifest. The command below can run before FITS preparation.

```sh
python -m mw_kd bikd-hi --verify-inputs --hi-raw-cube data/lab2.fit \
  --snapshot-root data/snapshots
```

Reconstruction records the normalized FITS digest in its output JSON.
Use an existing normalized cube by changing `hi_cube` in the notebook.
Use Galactic coordinates, LSR velocities and brightness temperature in K.
[LAB catalog and file list](https://cdsarc.cds.unistra.fr/viz-bin/ReadMe/VIII/76?format=html&tex=true) ·
[Kalberla et al. (2005)](https://doi.org/10.1051/0004-6361:20041864)

Both H I presets use all Galactic longitudes and take samples with
`|b| <= 10 deg`, `|v_LSR| <= 250 km/s` and brightness above 0.3 K.
They use an illustrative added Gaussian width of 6 km/s and project the SPH
velocity variance to the line of sight using isotropy. The 150 velocity
models and the LSR speed follow the CO ensemble. They approximate the
velocity field of the sampled H I layer using a midplane flow model.

Both H I presets split each distance bin into two samples for footprint
deposition using `footprint_radial_subsamples = 2`. Each sample carries
the same fraction of the bin's mass and area. The solver defaults to one
sample when the key is absent. The maps show pixels beyond footprint
coverage in light gray.

The H I notebook defaults to `hi_preset = "extended_height"`, which
includes emission within 2 kpc of the midplane. The comparison notebook
reads this result from `outputs/hi_cut_sensitivity/wide_height/`.
Choose `hi_preset = "baseline"` to use the
[0.5 kpc height limit](configs/bikd_hi.toml).

In the baseline preset, the ±10° latitude selection reaches only part of
the ±0.5 kpc slab within about 2.9 kpc of the Sun, so some nearby H I
emission falls outside the selection. The flaring outer layer can also
extend beyond the ±0.5 kpc slab. The ±250 km/s velocity selection excludes
some high-speed emission toward the Galactic center. The midplane flow
field comes from cool, dense simulation gas within 0.1 kpc of the plane
and omits any vertical rotation lag.

The optically thin conversion is
$N_{\rm HI}=1.823\times10^{18}\int T_B\,dv$ cm⁻² for $T_B$ in K and $dv$ in
km/s. The map is atomic hydrogen mass with a helium factor of 1.0. The
configuration models 21 cm emission as optically thin. Optical depth and
self-absorption can bias the estimate low, particularly in the inner Galaxy.
The resulting map and radial profile describe the selected disk layer and
velocity interval. [HI4PI discussion of the column-density conversion](https://www.aanda.org/articles/aa/pdf/2016/10/aa29178-16.pdf#page=5)

Cite Baba (2026b) for the BIKD method and Kalberla et al. (2005) for the
LAB data when using the H I workflow. [Baba (2026b)](https://doi.org/10.1093/pasj/psag045) · [Kalberla et al. (2005)](https://doi.org/10.1051/0004-6361:20041864)

## Compare molecular and atomic hydrogen

The individual [CO](notebooks/bikd_co_map.ipynb) and
[H I](notebooks/bikd_hi_map.ipynb) BIKD notebooks overlay digitized
Nakanishi & Sofue (2016) markers and error bars in the radial panel of
the map PDF and PNG. The literature values are scaled by the
configuration's helium factor to match the units of the BIKD panel.
Blank lower endpoints in the [reference CSV](reference_profiles/nakanishi_sofue_2016.csv)
continue below the published plotting range and are drawn with downward
triangles. [Nakanishi & Sofue (2016), published radial profiles](https://www.ioa.s.u-tokyo.ac.jp/~sofue/news/2016-pasj-MW3D-III-nakanishi.pdf#page=8)

With saved NPZ results, the notebooks can redraw the map and radial panel
without recomputing kinematic distances. For the command line, add
`--ns16` to include the literature profile and `--plot-only` to redraw from
the saved BIKD arrays.

The CO notebook overlays the six HMSFR maser-parallax spiral segments from
[Reid et al. (2019), Table 2](https://doi.org/10.3847/1538-4357/ab4a11) used in
Baba (2026b), Fig. 9(a). The curves use the tabulated radii and the azimuth
ranges of the parallax data. As in Fig. 9(a), the radii keep the
$R_0=8.15$ kpc scale of Reid et al. (2019) and are not rescaled to the
map's $R_0=8.3$ kpc. Set `show_reid2019_loci = False` to hide them.
To redraw the notebook figure from saved arrays at the command line, run
`python -m mw_kd fig8c --plot-only --ns16 --reid2019-loci`.

Open the [comparison notebook](notebooks/bikd_compare_co_hi.ipynb) once
the CO reconstruction and the selected H I preset have saved their NPZ and
JSON files. The comparison defaults to `extended_height`. For the original
H I result, select `baseline` in both notebooks. The maps use the same
blue logarithmic scale, black gas contours, red dashed stellar contours,
and Sun-centered longitude and distance guides as the individual BIKD
figures. The stellar contours use AGAMA
and the model potential. Set `python_executable` in the notebook if AGAMA
is installed in a different environment. The comparison uses hydrogen
mass with the helium contribution removed from the CO result and
computes 1 kpc annular averages on the same set of face-on pixels before
display smoothing. The BIKD lines show the ensemble means. The shaded
16–84% bands show the average of the pixelwise percentiles over the same
pixels, using the same definition as the individual BIKD figures.

The notebook overlays [digitized H I and H₂ markers and error bars](reference_profiles/nakanishi_sofue_2016.csv)
from the left panel of the published radial-profile figure. The literature
points retain their published radius scale. The two BIKD maps use different
midplane cuts, and the literature reconstruction uses different Galactic
constants, velocity models, and vertical integration.
[Nakanishi & Sofue (2016)](https://doi.org/10.1093/pasj/psv108)

The ratio panel divides the BIKD means and both edges of the 16–84%
bands by the published NS16 central values in each annulus.

By default, the figure is saved as `outputs/co_hi_bikd_extended_height_comparison.{png,pdf}`
and the annular means, percentile bounds, shared area fractions, reference points, and ratios are saved
in `outputs/co_hi_bikd_extended_height_radial_profiles.csv`. The baseline
comparison writes `outputs/co_hi_bikd_comparison.{png,pdf}` and
`outputs/co_hi_bikd_radial_profiles.csv`.

## Checked run

A clean Linux copy ran the three paper-reproduction notebooks with Python 3.12 and JupyterLab
4.7 dependencies. Both supported rotation curves were checked for the observed
CO map. The KD error analysis used 4,548,690 gas particles after the cuts and
obtained $V_c(8.3\,\mathrm{kpc})=229.533\,\mathrm{km\,s^{-1}}$. The BIKD
ensemble completed all 150 models from an empty cache and returned finite means
in all 50 radial bins. The 31 snapshots extracted from the data archives
and the FITS cube downloaded from the survey matched the input manifest.
The released split archives, with one snapshot per BIKD file and the KD
error snapshot in three parts, also extracted to files matching the manifest.
Both H I height presets and both wider-latitude variants completed all
150 models from empty caches, with finite means in all 50 radial bins.
Two radial footprint samples reduced the uncovered fraction inside 12 kpc
from 3.86% to 0.0039%. The original LAB file, potential, and 30 snapshots
matched the input manifest. The CO–H I comparison notebook ran with both
H I presets.

The longitude–velocity KD notebook ran from start to finish with
`run_reconstruction = True`. Of the 4,548,690 gas particles after the Fig. 5 cuts,
3,259,029 lie within $|b|<1^\circ$ and the longitude–velocity footprint.
The whole notebook took 4 min 19 s with three workers and a maximum
resident set size of 1.7 GiB, and its arrays matched the bundled lookup.
The point queries in the README returned probability masses summing to
one. The CO BIKD query at $\ell=12^\circ$, $v_{\rm LSR}=85$ km/s used all
150 models and took 20 s with six workers.

The paper-text configuration completed the one-snapshot check at
`Omega = 37.5`, `t = 300 Myr`, and five bar angles from an empty cache.
At $R=3.96\,\mathrm{kpc}$, its radial mean was 6.82 solar masses per square
parsec, compared with 7.55 for the bundled reproduction settings.

The following are measured Linux CLI runs using Python 3.12, with
`OMP_NUM_THREADS=1` and `OPENBLAS_NUM_THREADS=1`. Times include reading
inputs and saving plots. Maximum resident set size is for the measured
command. With multiple BIKD workers, total system memory depends on worker
count and multiprocess memory sharing.

| Workload | Workers | Elapsed | Maximum RSS |
| --- | ---: | ---: | ---: |
| Observed CO KD map, one rotation curve | 1 | 39 s | 0.20 GiB |
| Axisymmetric KD distance errors | 3 | 155 s | 0.85 GiB |
| BIKD, one snapshot and five bar angles, empty cache | 1 | 80 s | 1.11 GiB |

The full BIKD ensemble uses 30 snapshots. Allow tens of minutes with one
worker. Reducing `workers` lowers the memory needed for simultaneous
snapshot batches.

## Implementation and provenance

### Differences from the paper text

The bundled defaults reproduce the checked figure workflows. The settings
below distinguish the paper's method descriptions from the values used by
the released calculations.

| Analysis and parameter | Paper text | Bundled default |
| --- | --- | --- |
| Axisymmetric KD, turbulent dispersion | 7 km/s (Baba 2026a, §2.2) | `sigma_turb_kms = 1.0` |
| BIKD, LSR circular speed | 238 km/s (Baba 2026b, §2) | `v0_kms = 229.5` |
| BIKD, distance prior exponent | $p=1$ (Baba 2026b, §§2.2.3 and 3.1) | `prior_power = -0.5` |
| BIKD, added thermal width | 7 km/s (Baba 2026b, §2.2.2) | `sigma_th_kms = 0.0` |
| BIKD, likelihood variance from the SPH dispersion | $\sigma_{\rm 3D}^2/3$ (Baba 2026b, eq. 6) | `dispersion_variance_divisor = 1.0` |
| BIKD, helium mass factor | The CO-to-molecular-hydrogen conversion is specified without a helium factor (Baba 2026b, §4). | `helium_factor = 1.36` |

Select an alternative TOML through the notebook's `config_path` or CLI
`--config` and use a separate output directory. The
[7 km/s KD configuration](configs/fig5_sigma7.toml) changes the turbulent
dispersion. The [paper-text BIKD configuration](configs/fig8c_paper_text.toml)
changes the distance prior, thermal width, variance divisor and LSR speed
to the paper-text values and uses `helium_factor = 1.0`, so its map is
molecular hydrogen alone. To test the method changes with the archived LSR
speed, set `v0_kms = 229.5` in your copy.

The original research notebooks mentioned below are archival references
in the author's research workspace. They are not distributed with this
repository.
All cell indices below start at zero and refer to notebook order.

### Observed CO KD map

The reference is `paperBarRC/analysis/kd_NS2016.ipynb` in the
research workspace. Its last saved figure matches the published panels. The
CO reader, rotation curve and reconstruction are at indices 2, 7 and 9.
The plotting calls are at indices 10 and 16. The [observed CO configuration](configs/fig1.toml)
uses the notebook's 200-point distance grid from 0.01 to 40 kpc, fixed LSR
speed of 229.5 km/s, and 300 × 300 map cells across ±12 kpc. The code fits the
CO latitude profile within $|b|\leq5^\circ$ with two nonnegative
$\mathrm{sech}^2$ components of half-width 60 pc. Branches closer than 0.8 kpc
receive equal weights. Deposition uses positive brightness over the full cube
latitude range. The mass and area go into the cell at each voxel's projected
position, with branch weights and projected area $(s\cos b)^2\,\Delta l\,\Delta b$.

The plot applies the notebook's Gaussian smoothing of 1.0 and 1.5 pixels to
the zero-filled surface-density map, then displays it with `jet` on a common
logarithmic scale of 0.1–10 $M_\odot\,\mathrm{pc}^{-2}$ and overlays stellar
contours. The numerical output contains the unsmoothed mass, area and
surface density. The Sofue run agrees with a direct rerun of the original CO
cells over the full grid, with maximum absolute surface-density difference
$1.7\times10^{-12}\,M_\odot\,\mathrm{pc}^{-2}$.

The archived area convention, `area_definition = "sky_footprint"`, sums
per-channel sky footprints. Its reported $\Sigma$ is a footprint-weighted
column-density estimate. For otherwise equivalent sampling and masks it
scales with channel width. Channel-dependent maps on this scale cannot be
compared directly across surveys with different spectral resolution or to
the BIKD face-on surface-density scale. The mass conversion includes helium
through the factor 1.36.

The optional `area_definition = "face_on"` counts one face-on footprint
per longitude, velocity channel, and distance branch. It divides that
area among the emitting latitude pixels in proportion to their positive
brightness, using their projected lengths $s\cos b\,\Delta l$. The
brightness denominator includes all emitting latitude pixels in the
channel before clipping to the map. This puts each area share in the
same map cell as its mass.

The footprint's radial width $\Delta s$ is the channel width divided
by the magnitude of the numerical velocity gradient on the assigned
near or far branch. The floor `face_on_gradient_floor_kms_kpc` defaults
to 2 km/s/kpc to bound the inferred widths near the tangent point.
This cancels the explicit channel-width factor in mass divided by area
and avoids counting the footprint repeatedly when the latitude sampling
is finer. Changes in spatial sampling, masks and branch assignments can
still affect the result.

`sofue2017` rescales the tabulated radii by $8.3/8.0$ and speeds by $229.5/238$,
then interpolates linearly as in the original notebook. `baba2025` is an
additional comparison using the tabulated $m=0$ circular speed of the Baba
(2025) potential, with the same reconstruction and plotting workflow.
The latter keeps an LSR speed of 229.5 km/s, about 0.27 km/s above
the table's circular speed at the solar radius (229.23 km/s).
[Sofue (2017) table](https://www.ioa.s.u-tokyo.ac.jp/~sofue/htdocs/2017paReview/) ·
[Baba (2025)](https://doi.org/10.3847/1538-4357/adf2a3)

### Axisymmetric KD distance errors

The [axisymmetric KD configuration](configs/fig5.toml) selects the axisymmetric
$m=0$ component of the Baba (2025) potential, evaluates
$V_0=V_c(8.3\,\mathrm{kpc})$, and uses a turbulent dispersion of 1 km/s with a
flat prior. The code searches 1,000 LOS grid points from 0.01 to 40 kpc and
selects the near or far solution closest to each particle's known distance.
Both errors are averaged in 80 pc pixels at the true positions with
particle-mass weights, as defined in equations 11–12. The true-density
contours use the notebook's Gaussian smoothing. The density image has a
display offset of $1\,M_\odot\,\mathrm{pc}^{-2}$.

Indices 13 (calculation) and 27 (plot) in the archived
`kd_map_barpot_Baba2026.ipynb` show the run with the Sofue curve and 1 km/s
that matches the published Sofue comparison. The paper describes masking
very low true surface densities in the distance-error panel. The bundled
plot masks empty error cells and applies no additional true-density
threshold. We
compared the $m=0$ runs with 1 and 7 km/s against the published axisymmetric
error maps, using the same snapshot and weighting for both runs.
We read the published colors at 29,089 grid centers with valid non-neutral
colors in both error panels and inverted their color scales. The approximate
mean absolute differences for 7 and 1 km/s were 0.33 and 0.10 kpc in panel
(b) and 4.02 and 1.02 percentage points in panel (c). These estimates use
the clipped display ranges of the PDF panels.

The [longitude–velocity notebook](notebooks/axisymmetric_kd_distance_errors_lv.ipynb)
reuses the same snapshot, gas cuts, rotation curve and KD inversion. It
first draws the circular line-of-sight velocity, the signed KD sensitivity
$(\partial V_{\rm LSR}^{\rm circ}/\partial d)^{-1}$, and the mass-weighted
non-circular line-of-sight velocity in the Galactic plane, following Baba
(2026a, Fig. 2, Section 2.3, Fig. 4c and eq. 10). It then keeps particles
with $|b|<1^\circ$, bins them by longitude and simulated LSR velocity in
$1^\circ\times5$ km/s cells over $-60.5^\circ\leq\ell<60.5^\circ$ and
$-350\leq v_{\rm LSR}<350$ km/s, and stores mass-weighted error statistics
and the true-distance histogram of each cell. Separate arrays give the
errors when the near or far circular solution is adopted, and when only
one circular solution exists. These maps and histograms are new analyses
that are not shown in Baba (2026a). The arrays read by `mw_kd.distance_query kd`
in the bundled [reference lookup](reference_distributions/fig5_kd_lookup.npz)
are identical to those in the notebook's NPZ from the checked run, which
records the snapshot path relative to the snapshot root.

### BIKD model ensemble map

The [BIKD configuration](configs/fig8c.toml) selects the equally
weighted $5\times 5\times 6$ ensemble at index 49 in the archived
`barKD_ensemble_mean.ipynb`. The observational posterior is defined at
index 39. It uses $R_0=8.3\,\mathrm{kpc}$,
$V_0=229.5\,\mathrm{km\,s^{-1}}$, a distance prior proportional to $s^{-0.5}$,
an instrumental width of 2 km/s, and zero added thermal width. It uses the
full 3D SPH variance in the likelihood. The Jacobian has $\beta=1$ and
a floor of 2 km/s/kpc. The velocity is evaluated along the midplane, and CO
emission is integrated within $|z|\leq0.15\,\mathrm{kpc}$. The calculation
uses the archived 10 km/s reachability padding and includes helium in the
mass conversion through a factor of 1.36.
The notebook's indexed footprint update uses the last contribution within
one update when several distance bins land in the same pixel. The
ensemble mean is defined on pixels with full coverage. The pixelwise
percentiles use the available models. As in the plot at index 51, the radial band
azimuthally averages the pixelwise percentile maps. The NPZ also includes
the percentiles of the individual models' radial profiles.

All 150 models were recalculated. Direct reruns of the original notebook
functions for the first and last models gave the same valid grid cells and a
maximum absolute surface-density difference of
$7.8\times10^{-12}\,M_\odot\,\mathrm{pc}^{-2}$. In the published PDF, we
sampled map colors close to the `Blues` color scale to limit the influence of
axes and overlays. The mean absolute RGB difference fell from 11.76 to 1.89
on the 0–255 scale. We digitized the blue mean profile at the 50 bin centers.
The mean absolute log difference fell from 0.151 to 0.012 dex. The baseline
was the previous public workflow, which used the parameters in the paper's
method section. These are image-based estimates. The saved calculation log
ends after 149 model reports, and the original 150-model arrays are
unavailable for a direct comparison with the final published result.

## License and data use

| Material | Terms and attribution |
| --- | --- |
| Project code, notebooks and tests | MIT License, copyright (c) 2026 Junichi Baba. See [LICENSE](LICENSE). |
| GC20 potential files and ASURA snapshot archives | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Cite Baba (2025) and the paper that uses the data. See [Baba (2025)](https://doi.org/10.3847/1538-4357/adf2a3) for the potential and the corresponding papers below for the reconstruction. |
| `rotation_curves/mw_circular_speed_JB.dat` | Circular-speed table generated from the [Baba (2025) potential](https://doi.org/10.3847/1538-4357/adf2a3). It is distributed under CC BY 4.0. |
| `rotation_curves/Sofue2017.dat` | Third-party tabulation from [Sofue (2017, PASJ, 69, R1)](https://www.ioa.s.u-tokyo.ac.jp/~sofue/htdocs/2017paReview/), redistributed unchanged for reproducibility. Cite Sofue (2017) when using it. |
| `reference_distributions/fig5_kd_lookup.npz` | KD error lookup derived from the Baba (2026a) Fig. 5 simulation snapshot. CC BY 4.0. Cite Baba (2025) and Baba (2026a). See [its description](reference_distributions/README.md). |
| `reference_profiles/nakanishi_sofue_2016.csv` | Values digitized from the radial-profile figure of [Nakanishi & Sofue (2016, PASJ, 68, 5)](https://doi.org/10.1093/pasj/psv108) for comparison plots. They are approximate readings, not the published tabulation. Cite Nakanishi & Sofue (2016) when using them. |
| Dame et al. CO FITS cube | Obtain it from the [source survey](https://lweb.cfa.harvard.edu/rtdc/CO/CompositeSurveys/). The repository and simulation archives exclude the observation. |


## Published figure references

| Analysis or comparison | Paper |
| --- | --- |
| Observed CO KD map | [Baba (2026a), panels 1(b) and 1(c)](https://doi.org/10.1093/pasj/psag021) |
| Axisymmetric KD distance errors | [Baba (2026a), figure 5](https://doi.org/10.1093/pasj/psag021) |
| BIKD model ensemble map | [Baba (2026b), panel 8(c)](https://doi.org/10.1093/pasj/psag045) |
| HMSFR maser-parallax spiral-arm overlay | [Baba (2026b), panel 9(a)](https://doi.org/10.1093/pasj/psag045) · [Reid et al. (2019), Table 2](https://doi.org/10.3847/1538-4357/ab4a11) |
| Sofue-curve simulation comparison in the archived notebook | [Baba (2026a), figure 9](https://doi.org/10.1093/pasj/psag021) |
