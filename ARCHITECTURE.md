# Architecture: Data Flow and Array Shapes

This page shows what goes into each module, what comes out, and the array shapes in between. Every function documents its own inputs, outputs, and method in its header: type `help pmd.extract_bin_corrections` (or any other function name) in MATLAB.

## Array conventions

| Array | Shape | Meaning |
| --- | --- | --- |
| `tomograms` | `[n_k/2 x N_alines x N_frames x 2]` | Complex tomograms of the two detection channels, positive depths |
| `JJ`, `Jcorr` | `[2 x 2 x Nz x N_alines x N_frames]` | Jones matrix of every pixel (complex); depth is dimension 3 |
| SO(3) matrices | `[3 x 3 x Nz x N_alines x N_frames]` | Round-trip retardance as a rotation of Stokes vectors (real) |
| Retardance vectors | `[3 x Nz x N_alines x N_frames]` | `[Q; U; V]`; length = retardance (rad); direction in the QU plane = 2 x optic axis orientation |

`n_k` = spectral samples per A-line, `Nz` = depth pixels after cropping, `N_alines` = A-lines per frame, `N_frames` = frames, `N_bins` = spectral bins.

## PMD compensation (`+pmd`)

Manuscript Section 2.3, Appendices A and B.

```mermaid
flowchart TD
    setup["setup_spectral_bins"] --> bins["bins"]
    tomograms["tomograms"] --> extract["extract_bin_corrections"]
    bins --> extract
    extract --> C_bins["C_bins\n[2x2 x N_bins]"]
    extract --> Jc_bins["Jc_bins\n[2x2 x Nz x N_alines x N_bins]"]
    extract --> mask["mask\n[Nz x N_alines]"]
    Jc_bins --> align["alignToCentralBinFullJones"]
    mask --> align
    align --> Q_bins["Q_bins\n[2x2 x 1 x N_bins]"]
    C_bins --> interp["interpolate_to_k"]
    Q_bins --> interp
    bins --> interp
    interp --> CQ["C_k, Q_k\n[2x2 x Nz]"]
    CQ --> apply["apply_correction"]
    JJ["JJ"] --> apply
    apply --> Jcorr["Jcorr"]
```

| Function | Takes | Returns |
| --- | --- | --- |
| `setup_spectral_bins` | `n_k`, `N_bins` | `bins`: overlapping Hann windows on the spectrum |
| `extract_bin_corrections` | `tomograms`, `bins` | `C_bins`: per-bin matrix that restores transpose symmetry; `Jc_bins`: symmetrized Jones matrices per bin; `mask`: pixels with enough signal |
| `alignToCentralBinFullJones` | `Jc_bins`, `mask` | `Q_bins`: per-bin matrix that aligns the bin to the central bin |
| `interpolate_to_k` | `C_bins`, `Q_bins`, `bins` | `C_k`, `Q_k`: both corrections at every wavenumber sample |
| `apply_correction` | `JJ`, `C_k`, `Q_k` | `Jcorr`: PMD-corrected, transpose-symmetric Jones matrices |

`unwrapJones1D` is a helper called by `interpolate_to_k`.

## Catheter correction (`+rotcorr`)

Manuscript Section 2.4, Eqs. (1)-(7). The corrections are applied to the Jones matrices. Filtered SO(3) matrices are used only to read the retardance at the catheter window surface.

```mermaid
flowchart TD
    filt["filtered SO(3) matrices\n+ surface position"] --> surf1["extract_surface_state"]
    surf1 --> so3["so3_surf\n[3x3 x N_alines x N_frames]"]
    so3 --> L["apply_L_correction"]
    Jcorr["Jcorr\n(PMD-corrected)"] --> L
    L --> JL["Jcorr_L"]
    L --> pL["processed_L\n(filtered SO(3))"]
    pL --> surf2["extract_surface_state"]
    surf2 --> qu["q_array, u_array\n[N_alines x N_frames]"]
    JL --> V["apply_V_correction"]
    qu --> V
    V --> out["R_rt_V, processed_V\n(corrected retardance, SO(3))"]
```

| Function | Takes | Returns |
| --- | --- | --- |
| `extract_surface_state` | retardance vectors, filtered SO(3) matrices, surface position | `q_array`, `u_array`, `so3_surf`: retardance at the window surface for each A-line |
| `apply_L_correction` | `Jcorr`, `so3_surf` | `Jcorr_L`: Jones matrices with the static catheter retardance removed; `processed_L`: filtered SO(3) copy, for reading the surface again |
| `apply_V_correction` | `Jcorr_L`, `q_array`, `u_array` | `R_rt_V`, `processed_V`: corrected retardance, unfiltered and filtered |

Both correction functions also take the filter weights `det_mag` and the filter kernel (next section). `findL1` and `unwrapOA1D` are helpers called by `apply_L_correction`.

## Spatial filtering

The catheter correction filters SO(3) matrices in three steps:

1. Weight each pixel by `det_mag` `[Nz x N_alines x N_frames]`, the magnitude of the Jones determinant normalized to [0, 1], so that low-signal pixels count less.
2. Filter every matrix element with the 2D kernel you supply (axial x lateral), using circular boundaries.
3. Project the result back onto SO(3) with `shared.projectToSO3`, because averaging matrix elements does not preserve a rotation matrix.
