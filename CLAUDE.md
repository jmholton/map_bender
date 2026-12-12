# CLAUDE.md

Guidance for Claude Code (or any assistant) working in a clone of this repository.

## What this repository is

`bendfinder.py` fits a smooth, periodic 3D coordinate-shift field (the "PSDVF")
that maps one crystal form of a protein onto another (different humidity,
temperature, dose, ligand, or a genuinely different cell). The field is a
truncated Fourier series over real Miller-index sine/cosine terms, solved by
SVD with space-group symmetry constraints, then used to bend the moving model
and resample its map into the reference frame so the two can be compared
directly (bent map, difference map, Riso-style "Rbent"). `README.md` is the
user-facing description and has the parameter table; read it first.

## Layout

| Path | What |
|------|------|
| `bendfinder.py` | The whole package (~8,000 lines): fitting, symmetry, origin/altindex resolution, map I/O, refinement wrapper, `fitreso_scan`, CLI (`main()`) |
| `altalign.py` | Standalone altindex + origin search (same logic as bendfinder's internal `resolve_altindex`); writes both H and R settings for rhombohedral obverse/reverse cases |
| `test_symm_all_sgs.py` | Symmetry-constraint test over all 65 Sohncke space groups |
| `magdoff/test_magdoff.py` | Synthetic-deformation recovery test (7rsa: 0.5% cell scale, 0.5 deg rotation) |
| `run_all_tests.com` | tcsh gamut runner: downloads inputs from RCSB, runs the two tests and 8 `fitreso_scan` examples plus porin altalign, prints PASS/FAIL |
| `examples/<system>/` | Per-system `runme.sh` + README + reference `scan_fitreso*.log` (lyso, dhfr, myoglobin, raddam, insulin, temperature, magdoff); `examples/3aw6_3aw7/` is for the old tcsh prototype |
| `combined_score.py`, `dipole_trajectory.py`, `embossing_check.py` | Post-hoc diagnostics on a scan directory |
| `PSDVF_REGULARIZATION.md`, `SIGMAA_FC_FILL.md` | Design notes for the regularization and the sigmaA missing-reflection fill |
| `bendfinder.com`, `origins.com` | Historical tcsh prototype and origin helper (need gnuplot 5 and classic CCP4 programs); not maintained. `origins.com` calls a `sfall_gemmi.py` that is not in the repo |
| `run_test.py` | Old phenix-based driver with hard-coded install paths; treat as historical |

## Dependencies

- Python 3.8+ with numpy, scipy and gemmi. `ccp4-python` (from CCP4) has all
  three and is what the scripts' shebangs and examples use.
- Source CCP4 (`ccp4.setup-sh` / `ccp4.setup-csh`) so `$CCP4`, `$CLIBD_MON`
  and `PATH` are set. bendfinder finds external programs on `PATH` first, then
  under `$CCP4/bin`: `refmac5` (refinement, `run_refinement`), `ctruncate`
  (I -> F for intensity-only MTZs), `gemmi` executable (sfcalc for the sigmaA
  fill), `cif2mtz` (test runner). `CLIBD_MON` is needed for the bondZ/angZ
  geometry check; without it those columns print `--`.
- `phenix.refine` on `PATH` is used only as a fallback if `refmac5` is absent.
- Network access to files.rcsb.org for the example/test downloads (`wget`
  in `runme.sh`, `curl` in `run_all_tests.com`).
- SBGrid installs CCP4 and Phenix under `/programs`; any standard install
  works. No GPU, no compilation.

## Running

```sh
# Python API
ccp4-python -c "import sys; sys.path.insert(0,'/path/to/map_bender'); \
  from bendfinder import fitreso_scan; \
  fitreso_scan(mov_pdb='mov.pdb', ref_pdb='ref.pdb', mov_mtz='mov.mtz', ref_mtz='ref.mtz', scan_dir='scan')"

# CLI (key=value options; see the module docstring / --help)
ccp4-python bendfinder.py mov.pdb ref.pdb mov.mtz ref.mtz run_refinement scan_dir=scan_fitreso
ccp4-python bendfinder.py mov.pdb ref.pdb fitreso=7            # coordinates only

# Minimal example (downloads 3aw6/3aw7, ~10 min on one core)
cd examples/lyso && sh runme.sh
```

MTZ inputs are expected to carry 2Fo-Fc coefficients (`FWT/PHWT` from refmac or
`2FOFCWT/PH2FOFCWT` from phenix); pass `run_refinement` to generate them from
raw Fobs. Each example directory ships a reference `scan_fitreso.log` to diff
against. Output per scan point: `bent.pdb`, `bent.map`, `bent.mtz`
(`FDM/PHIDM` + `DELFWT/PHDELWT`, opens in Coot), `diff_norm.map`, `PSDVF.mtz`.

## Tests

- `ccp4-python test_symm_all_sgs.py` - expect "Constrained fit: 65/65".
- `run_all_tests.com` (tcsh) - full gamut, long (porin alone is about an hour).
  Run from the repo root; it creates `lyso/`, `dhfr/`, ... there.
- Portability caveats in the current code: `run_all_tests.com` wraps every step
  in Slurm `srun` and falls back to a fixed CCP4 path if `$CCP4` is unset, and
  `magdoff/test_magdoff.py` and `combined_score.py` contain hard-coded absolute
  paths. Without Slurm, drop the `srun -c $NCPUS` prefixes (or make them
  conditional); fix the magdoff paths to be relative to the script before
  relying on it. The `examples/*/runme.sh` scripts are already portable.
- Optional speed-up: a threaded BLAS (e.g. OpenBLAS with
  `OPENBLAS_NUM_THREADS`) makes the SVDs several times faster than a
  single-threaded reference BLAS.

## Conventions and gotchas

- tcsh for `.com` scripts: no `2>&1` or `&&`-style bash idioms; use `>&`, `|&`.
- **Sign of the difference map:** `subtract='ref'` (default) gives
  diff = bent - ref; `subtract='bent'` flips it (used for dose series so
  positive = appearing with dose). The flip is exact negation.
- **Never substitute Fcalc for user-supplied Fobs.** Incomplete MTZs (< 99%
  SG-ASU) are refused unless `fill_asu=True` (CLI `--fill-fcalc`). Default
  `fill_method='nan'` adds empty rows so refmac generates model-only FWT on its
  own scale; `fill_method='sigmaa'` fills missing rows with D*|Fc| scaled to Fo.
  Raw absolute-scale Fcalc in FP was tried and broke refinement (scale mismatch).
- **Symmetry in fractional coordinates uses R^-1, not R^T.** They differ for
  trigonal/hexagonal groups; using R^T gives large violations there.
  `test_symm_all_sgs.py` catches this. The HKL set must be orbit-complete
  (all HKLs to a resolution, not a truncated count).
- **Map->MTZ uses numpy FFT, not gemmi `prepare_asu_data`**, which drops
  reflections for trigonal/hexagonal groups in some gemmi versions. Writers emit
  one row per SG-unique HKL (writing P1-equivalent copies scales the map by N).
  numpy uses -2*pi*i, crystallography +2*pi*i: F(h) = F_grid[-h] * V/N.
- `interpolate_map` pads 5 voxels (reflect) before cubic splines; ASU maps are
  expanded to the full cell (`read_ccp4_fullcell`) before scanning. Do not
  reduce the padding or pass `mov_fullcell=False`.
- `PSDVF.mtz` `dX/dY/dZ` amplitudes are in Angstrom (fractional x cell edge);
  `load_fitparams` converts back using the history tag. `SNR` is stored
  pre-weighting. `dR/PHIR` is a write-only diagnostic.
- When editing a PDB's CRYST1 to make a test, strip SCALE/ORIGX records or
  gemmi keeps using the old fractionalization.
- Rhombohedral pairs can need an obverse<->reverse operator that is not in the
  space group's normalizer; use `altalign.py`, which writes `_H32` and `_R32R`
  outputs. When rewriting an MTZ cell, update the per-dataset cells too (CCP4
  reads those).
- `eval_shift_field` is (voxels x HKLs) in memory; large maps must be chunked
  (`chunk_size` in `fitreso_scan`).
- Regularization defaults (`bound_by_obs=True`, `pnn_mode='softpnna_kth'`) exist
  to stop the field ringing between constrained atoms at fine `fitreso`; see
  `README.md` and `PSDVF_REGULARIZATION.md` before changing them.
- `phenix.refine` cycles parameter is `refinement.main.number_of_macro_cycles`.
