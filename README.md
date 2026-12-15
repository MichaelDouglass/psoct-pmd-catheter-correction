# psoct-pmd-catheter-correction: PMD Compensation and Catheter Correction for PSOCT

## Purpose

This toolbox provides two self-contained correction modules for PSOCT systems, one of which is for system-induced correction applicable to many PSOCT implementations, and the other is a correction specifically for catheter implementations:

1. **PMD Compensation** (`+pmd`): compensation of wavelength-dependent polarization mode dispersion, based on spectral binning
2. **Catheter Correction** (`+rotcorr`): correction of the static and scan-angle-dependent retardance of a rotating forward-facing catheter

## Requirements

- MATLAB R2021b or newer (the code uses `pagesvd`, `pagemtimes`, and `arguments` blocks)
- Image Processing Toolbox (`imfilter`)
- Signal Processing Toolbox (`hann`)
- Statistics and Machine Learning Toolbox, on older MATLAB releases only (`quantile`)

Tested with MATLAB R2024b.

## Citation

This toolbox accompanies the following manuscript, currently under review:

> M. Douglass, M. Sheft, A. M. Rollins, and M. Villiger, "Depth-resolved optic axis orientation mapping with a forward-facing PSOCT catheter," manuscript under review (2026).

If you use this code, please cite the manuscript. This entry will be updated with the journal reference and DOI upon publication.

```bibtex
@unpublished{douglass2026forwardfacing,
  author = {Douglass, Michael and Sheft, Maxina and Rollins, Andrew M. and Villiger, Martin},
  title  = {Depth-resolved optic axis orientation mapping with a forward-facing {PSOCT} catheter},
  note   = {Manuscript under review},
  year   = {2026}
}
```

These modules operate on Jones matrices that have already been constructed from raw interferograms. In the accompanying manuscript, the interferometer uses a Polarization Delay Unit, and this step follows conventional OCT processing (background subtraction, chromatic dispersion correction, and falloff correction) and subpixel alignment to create a Jones Matrix at each pixel. These modules are designed to be used independently or together.

## Input Data

The input to this toolbox is a **Jones matrix volume** `JJ` of shape `[2 x 2 x N_z x N_alines x N_frames]`. A detailed description of the data flow is provided in [ARCHITECTURE.md](ARCHITECTURE.md). The toolbox assumes you have already performed standard processing to retrieve tomograms:

## Example Data

The demo scripts use one example data set, `fringes_standard_process.mat` (about 236 MB): fringes of an optic axis target collected with the forward-facing catheter. It is too large for this repository and is hosted separately on Zenodo:

> [https://doi.org/10.5281/zenodo.25257669](https://doi.org/10.5281/zenodo.25257669)

Download the file and place it in a folder named `data` at the top level of the toolbox, so that its path is `data/fringes_standard_process.mat`. `demo_pmd_correction.m` also saves its outputs to that folder for `demo_rotation_correction.m`.

## What's in the toolbox

| Folder | Contents |
| --- | --- |
| `+pmd/` | PMD compensation (manuscript Section 2.3, Appendices A and B) |
| `+rotcorr/` | Catheter correction for the forward-facing probe (Section 2.4) |
| `+shared/` | Small Jones and rotation-matrix utilities used by both |
| `examples/` | One demo script per module |

### PMD compensation by Step

| Step | Function | What it does |
| --- | --- | --- |
| 1 | `pmd.setup_spectral_bins` | Lays out overlapping spectral bins |
| 2 | `pmd.extract_bin_corrections` | Finds, for each bin, the matrix that restores transpose symmetry |
| 3 | `pmd.alignToCentralBinFullJones` | Aligns every bin to the central bin (Appendix A) |
| 4 | `pmd.interpolate_to_k` | Unwraps the correction generators (Appendix B) and interpolates them to every wavenumber |
| 5 | `pmd.apply_correction` | Applies the correction in the wavenumber domain |

`pmd.unwrapJones1D` is a helper called by step 4.

### Catheter correction by Step

| Step | Function | What it does |
| --- | --- | --- |
| 1 | `rotcorr.extract_surface_state` | Reads the retardance at the catheter window for each A-line |
| 2 | `rotcorr.apply_L_correction` | Removes the static catheter retardance (Eqs. 1-3) |
| 3 | `rotcorr.extract_surface_state` | Reads the surface again after step 2 |
| 4 | `rotcorr.apply_V_correction` | Removes the scan-angle-dependent retardance (Eqs. 4-7) |

`rotcorr.findL1` and `rotcorr.unwrapOA1D` are helpers called by step 2.

### Shared utilities

| Function | What it does |
| --- | --- |
| `shared.makeJones` | Retardance and diattenuation vectors to Jones matrix |
| `shared.JonesDecomp` | Jones matrix to retardance and diattenuation vectors |
| `shared.wrapJones` | Reduces those vectors to their shortest representation |
| `shared.makeRot3x3` | Rotation vector to SO(3) matrix |
| `shared.decomposeRot` | SO(3) matrix to rotation vector |
| `shared.projectToSO3` | Projects a filtered matrix back onto SO(3) |
| `shared.findFirstEdgeInVolume` | Finds the first edge in each A-line (used by the demo to locate the catheter window surface) |

## Usage

```matlab
% From .\examples\*.m

% Add toolbox to path
% Adds all directories with leading "+" as packages
addpath('..\.\')

% Functions in packages with leading "+" are automatically accessible
% as "package.function" seen in the tables above and the examples below 

% --- PMD Correction ---
bins = pmd.setup_spectral_bins(n_k, N_bins);
[C_bins, Jc_bins, mask] = pmd.extract_bin_corrections(tomograms, coarse_crop, ...
    shiftPhase_mat, bins, snr_thresh, window_exclude);
Q_bins = pmd.alignToCentralBinFullJones(Jc_bins, mask);
[C_k, Q_k] = pmd.interpolate_to_k(C_bins, Q_bins, bins, size(JJ, 3));
Jcorr = pmd.apply_correction(JJ, C_k, Q_k);

% --- Catheter Correction ---
[q_arr, u_arr, so3_surf] = rotcorr.extract_surface_state(A_out, processed_matrices, surface_vol);
[Jcorr_L, proc_L] = rotcorr.apply_L_correction(Jcorr, so3_surf, det_mag, hh);
[q_arr_L, u_arr_L] = rotcorr.extract_surface_state(shared.decomposeRot(proc_L), proc_L, surface_vol);
[R_rt_V, proc_V] = rotcorr.apply_V_correction(Jcorr_L, q_arr_L, u_arr_L, det_mag, hh);
```

## License

Released under the MIT License. See [LICENSE](LICENSE).
