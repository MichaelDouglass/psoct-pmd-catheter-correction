%% demo_pmd_correction.m
% Demonstrates the PMD correction workflow using this toolbox.
%
% This example shows how to use the +pmd module to correct for
% polarization mode dispersion in PSOCT data.
%
% WORKFLOW:
%   1. Load the fringe data
%   2. Create tomograms and Jones matrices
%   3. Set up spectral bins
%   4. Symmetrizing correction matrix per spectral bin
%   5. Align bins to the central bin (manuscript Appendix A)
%   6. Unwrap the generators and interpolate to k (manuscript Appendix B)
%   7. Apply the correction to the Jones matrices
%   8. Spatial filtering and cumulative retardance
%   9. Save the outputs for demo_rotation_correction.m

clear; clc; close all

%% 0. Add toolbox to path
addpath(fileparts(mfilename('fullpath')))  % this folder (examples)
addpath(fullfile(fileparts(mfilename('fullpath')), '..'))  % the toolbox root

% Folders that start with "+" are MATLAB packages. With the toolbox root on
% the path, their functions are called as pmd.setup_spectral_bins(), etc.


%% 1. Load your Fringe data
% Replace these with your actual data loading code.
% Instantiate the following variable from your data:
%   interferograms  [n_k x N_alines x N_frames x 2]

% For a depth-multiplexed system, you will also need:
%   coarse_crop     [1 x N_z]  (depth indices)
%   os_value    [1 x 1] (subpixel shift)

% Load example data (Optic axis target collected with catheter)
data_file = fullfile(fileparts(mfilename('fullpath')), '..', 'data', ...
    'fringes_standard_process.mat');
if ~isfile(data_file)
    error(['Example data not found at %s. See the Example Data section ' ...
        'of README.md for the download link.'], data_file);
end
load(data_file)

%% 2. Create tomograms and Jones Matrix from Fringes
% This may be different depending on collection system in use. For the
% system in the accompanying manuscript, we use a polarization delay unit
% necessitating the use of subpixel offset to build the Jones Matrix

tomograms = fft(interferograms, [], 1);
tomograms = tomograms(1:end/2, :, :, :);

% Only look at the top half of the frame
frame_crop = 1:floor(size(tomograms, 1)/2);


% Visualization
display_frame = floor(size(tomograms, 3)/2);

% The red dashed lines mark the depth range that is kept (frame_crop)
figure('Name', 'Tomograms')
subplot(1, 2, 1)
imagesc(20*log10(abs(tomograms(:, :, display_frame, 1))))
colormap("gray")
hold on
yline(frame_crop(1), 'r--')
yline(frame_crop(end), 'r--')
title('Tomogram intensity, channel 1 (dB)')
xlabel('A-line'); ylabel('Depth (pixels)')

subplot(1, 2, 2)
imagesc(20*log10(abs(tomograms(:, :, display_frame, 2))))
colormap("gray")
hold on
yline(frame_crop(1), 'r--')
yline(frame_crop(end), 'r--')
title('Tomogram intensity, channel 2 (dB)')
xlabel('A-line'); ylabel('Depth (pixels)')

% Create full intensity image

% Subpixel Alignment and Jones Matrix Instantiation
shiftPhase = os_value*(0:size(tomograms,1)-1)*2*pi/size(tomograms,1)/2*2;
shiftPhase_mat = repmat(exp(1i*shiftPhase(:)), 1, size(tomograms, 2));

% Coarse Pixel Cutting in z-domain for S-Images
tom11 = squeeze(tomograms(frame_crop,:,:, 1));
tom21 = squeeze(tomograms(frame_crop,:,:, 2));

tom12 = ifft(bsxfun(@times,fft(squeeze(tomograms(:, :, :, 1))),shiftPhase_mat));
tom12 = tom12(frame_crop,:, :);
tom22 = ifft(bsxfun(@times,fft(squeeze(tomograms(:, :, :, 2))),shiftPhase_mat));
tom22 = tom22(frame_crop,:, :);

intensity = sqrt(abs(tom11).^2 + abs(tom12).^2 + abs(tom21).^2 + abs(tom22).^2);

% Create Jones Matrix
% Jones matrix of every pixel: [2 x 2 x Nz x N_alines x N_frames]
JJ = [shiftdim(tom11,-2),shiftdim(tom12,-2);shiftdim(tom21,-2),shiftdim(tom22,-2)];

% Plot the Intensity
figure('Name', 'Intensity')
subplot(2, 4, [1 2 5 6])
imagesc(20*log10(abs(intensity(:, :, display_frame))))
colormap("gray")
cb = colorbar; cb.Label.String = 'Intensity (dB)';
clim([70 115])
title('Total intensity')
xlabel('A-line'); ylabel('Depth (pixels)')

subplot(2, 4, 3)
imagesc(20*log10(abs(tom11(:, :, display_frame))))
title('J_{11} (dB)')

subplot(2, 4, 4)
imagesc(20*log10(abs(tom12(:, :, display_frame))))
title('J_{12} (dB)')

subplot(2, 4, 7)
imagesc(20*log10(abs(tom21(:, :, display_frame))))
title('J_{21} (dB)')

subplot(2, 4, 8)
imagesc(20*log10(abs(tom22(:, :, display_frame))))
title('J_{22} (dB)')

%% 3. Set Up Spectral Bins
N_bins = 9;       % Number of spectral bins
n_k = size(interferograms, 1);  % Interferogram length

bins = pmd.setup_spectral_bins(n_k, N_bins);

% Visualize the bins
figure('Name', 'Spectral Bins');
plot(bins.windows);
xlabel('Spectral sample (k-point)');
ylabel('Window amplitude');
title(sprintf('%d Spectral Bins with 50%% Overlap', N_bins));

%% 4. Symmetrizing Correction per Spectral Bin
% For each bin: the matrix C that best restores transpose symmetry, and
% the symmetrized Jones matrices of that bin (needed for the alignment).
% Input: the tomograms (positive depths, no spectral window).
snr_thresh = 10;      % dB above noise floor
window_exclude = 60;  % pixels to exclude at top (catheter window)

[C_bins, Jc_bins, mask, r_p, d_p] = pmd.extract_bin_corrections(...
    tomograms, frame_crop, shiftPhase_mat, ...
    bins, snr_thresh, window_exclude);

% Visualize raw correction vectors (matrix logarithm of C, not unwrapped)
figure('Name', 'Raw Correction Vectors');
subplot(2,1,1);
plot(1:N_bins, r_p', 'o-', 'LineWidth', 1.5);
legend('Q', 'U', 'V'); xlabel('Bin'); ylabel('r_p');
title('Retardance correction vectors (RAW)');

subplot(2,1,2);
plot(1:N_bins, d_p', 'o-', 'LineWidth', 1.5);
legend('Q', 'U', 'V'); xlabel('Bin'); ylabel('d_p');
title('Diattenuation correction vectors (RAW)');

%% 5. Align Bins to the Central Bin (manuscript Appendix A)
% One general Jones matrix Q per bin, such that Q.' * J_bin * Q matches the
% central bin. The central bin is the identity.
Q_bins = pmd.alignToCentralBinFullJones(Jc_bins, mask);

%% 6. Unwrap the Generators and Interpolate to k (manuscript Appendix B)
% The generators of C and Q are unwrapped across the bins, starting at the
% central bin, then fitted across the spectrum.
n_depth = size(JJ, 3);
poly_order = 3;

[C_k, Q_k, gen] = pmd.interpolate_to_k(C_bins, Q_bins, bins, n_depth, poly_order);

% Visualize the unwrapped generators: they should vary smoothly with bin
figure('Name', 'Unwrapped Generators');
subplot(2,2,1);
plot(1:N_bins, gen.r_p', 'o-', 'LineWidth', 1.5);
legend('Q', 'U', 'V'); xlabel('Bin'); title('C: retardance (unwrapped)');
subplot(2,2,2);
plot(1:N_bins, gen.d_p', 'o-', 'LineWidth', 1.5);
legend('Q', 'U', 'V'); xlabel('Bin'); title('C: diattenuation (unwrapped)');
subplot(2,2,3);
plot(1:N_bins, gen.r_q', 'o-', 'LineWidth', 1.5);
legend('Q', 'U', 'V'); xlabel('Bin'); title('Alignment: retardance');
subplot(2,2,4);
plot(1:N_bins, gen.d_q', 'o-', 'LineWidth', 1.5);
legend('Q', 'U', 'V'); xlabel('Bin'); title('Alignment: diattenuation');

fprintf('C_k size: %s\n', mat2str(size(C_k)));
fprintf('Q_k size: %s\n', mat2str(size(Q_k)));

%% 7. Apply Correction
Jcorr = pmd.apply_correction(JJ, C_k, Q_k);

fprintf('PMD correction complete. Jcorr size: %s\n', mat2str(size(Jcorr)));

%% 8. Spatial Filtering and Cumulative Retardance (manuscript Section 2.4)
% Isolate the retardance of each pixel as an SO(3) rotation matrix, average
% neighboring pixels with a 2D Hanning kernel, and project the result back
% onto SO(3). The filtered matrices are the input to the catheter correction
% (see demo_rotation_correction.m).

% Retardance of the corrected Jones matrices, as SO(3) matrices
[r, d] = shared.JonesDecomp(Jcorr);
[r, ~] = shared.wrapJones(r, d);
R_rt = shared.makeRot3x3(r);

% Filter weights: magnitude of the Jones determinant, scaled by its 90th
% percentile and clipped to 1, so that low-signal pixels count less
det_mag = squeeze(abs(Jcorr(1,1,:,:,:) .* Jcorr(2,2,:,:,:) - ...
                      Jcorr(1,2,:,:,:) .* Jcorr(2,1,:,:,:)));
det_mag = det_mag / quantile(det_mag, 0.90, 'all');
det_mag(det_mag > 1) = 1;

% 2D Hanning kernel. Each window is 1.5x the width set below, rounded to an
% odd length.
fwz = 8;    % axial (pixels)
fwx = 48;   % lateral (pixels)
kz = round(fwz * 1.5);  kz = kz + (mod(kz, 2) == 0);
kx = round(fwx * 1.5);  kx = kx + (mod(kx, 2) == 0);
hh = hann(kz) * hann(kx)';
hh = hh / sum(hh(:));

% Weighted filter with MATLAB's imfilter, then projection back onto SO(3)
weighted = R_rt .* repmat(permute(det_mag, [4, 5, 1, 2, 3]), [3, 3, 1, 1, 1]);
processed_matrices = imfilter(weighted, shiftdim(hh, -2), 'circular');
processed_matrices = shared.projectToSO3(processed_matrices, true);
clear weighted

% Cumulative round-trip retardance (0 to pi), before and after filtering
A_unfiltered = shared.decomposeRot(R_rt);
A_out = shared.decomposeRot(processed_matrices);
cumul_ret_unfiltered = squeeze(sqrt(sum(A_unfiltered.^2)));
cumul_ret = squeeze(sqrt(sum(A_out.^2)));

figure('Name', 'PMD-Corrected Cumulative Retardance', 'Position', [100 100 1100 420]);
subplot(1, 2, 1);
imagesc(cumul_ret_unfiltered(:, :, display_frame));
cb = colorbar; cb.Label.String = 'Cumulative round-trip retardance (rad)'; clim([0 pi]);
title('Cumulative retardance, unfiltered');
xlabel('A-line'); ylabel('Depth (pixels)');

subplot(1, 2, 2);
imagesc(cumul_ret(:, :, display_frame));
cb = colorbar; cb.Label.String = 'Cumulative round-trip retardance (rad)'; clim([0 pi]);
title('Cumulative retardance, filtered');
xlabel('A-line'); ylabel('Depth (pixels)');

%% 9. Save the Outputs for demo_rotation_correction.m
% demo_rotation_correction.m loads this file when these variables are not in
% the workspace, so the PMD correction does not need to be repeated.
output_dir = fullfile(fileparts(mfilename('fullpath')), '..', 'data');
if ~isfolder(output_dir)
    mkdir(output_dir);
end
output_file = fullfile(output_dir, 'pmd_demo_output.mat');

% The -v7.3 format is used because the default MAT-file format cannot hold
% a variable larger than 2 GB, which larger data sets can exceed.
save(output_file, 'Jcorr', 'processed_matrices', 'A_out', 'det_mag', 'hh', ...
    'intensity', '-v7.3');
fprintf('Saved the outputs to %s\n', output_file);
