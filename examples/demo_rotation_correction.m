%% demo_rotation_correction.m
% Demonstrates the catheter correction workflow using this toolbox.
%
% This example shows how to use the +rotcorr module to correct for
% static (L) and scan-angle-dependent catheter retardance in PSOCT data
% acquired with a rotating forward-facing catheter.
%
% PREREQUISITES:
%   Run demo_pmd_correction.m first. This script uses its outputs: Jcorr
%   (PMD-corrected Jones matrices), processed_matrices (filtered SO(3)),
%   A_out (retardance vectors), det_mag (filter weights), hh (filter
%   kernel), and intensity. They are taken from the workspace if present,
%   and otherwise loaded from data/pmd_demo_output.mat, which
%   demo_pmd_correction.m saves when it finishes.
%
% WORKFLOW:
%   1. Find the catheter window surface
%   2. Extract surface state (Q, U, SO(3) at the surface)
%   3. Apply the static correction (remove the static catheter retardance L)
%   4. Re-extract surface state after the static correction
%   5. Apply the scan-angle-dependent correction

%% 0. Add toolbox to path
addpath(fileparts(mfilename('fullpath')))
addpath(fullfile(fileparts(mfilename('fullpath')), '..'))

%% 1. Inputs From demo_pmd_correction.m
%   Jcorr               [2 x 2 x Nz x N_alines x N_frames]   PMD-corrected Jones matrices
%   processed_matrices  [3 x 3 x Nz x N_alines x N_frames]   Filtered SO(3)
%   A_out               [3 x Nz x N_alines x N_frames]       Retardance vectors
%   det_mag             [Nz x N_alines x N_frames]           Filter weights
%   hh                  [kz x kx]                            Filter kernel
%   intensity           [Nz x N_alines x N_frames]
required = {'Jcorr', 'processed_matrices', 'A_out', 'det_mag', 'hh', 'intensity'};
output_file = fullfile(fileparts(mfilename('fullpath')), '..', 'data', ...
    'pmd_demo_output.mat');

in_workspace = true;
for v = required
    in_workspace = in_workspace && exist(v{1}, 'var') == 1;
end

if ~in_workspace
    if ~isfile(output_file)
        error('Outputs of demo_pmd_correction.m not found. Run demo_pmd_correction.m first.');
    end
    fprintf('Loading the outputs of demo_pmd_correction.m from %s\n', output_file);
    load(output_file, required{:});
end

%% 2. Find the Catheter Window Surface
% The catheter correction reads the polarization state at the outer surface
% of the catheter window (z = 0 in the manuscript). It is found as the first
% edge in each A-line, below the rows that lie inside the catheter.
window_exclude = 60;    % rows at the top of the image that are skipped
edge_thresh = 5.8;      % Sobel edge threshold on the intensity image (dB)

intensity_dB = 20*log10(abs(intensity));
surface_vol = shared.findFirstEdgeInVolume(intensity_dB(window_exclude:end, :, :), edge_thresh);
surface_vol(surface_vol < 1) = 1;
surface_vol = int16(surface_vol) + window_exclude;   % back to full-image rows

% Check the surface: the red line should follow the bright window surface
figure('Name', 'Surface Detection');
imagesc(intensity_dB(:, :, 1)); colormap gray; hold on;
plot(surface_vol(:, 1), 'r-', 'LineWidth', 1.5);
xlabel('A-line'); ylabel('Depth (pixels)');
title('Detected catheter window surface');

%% 3. Extract Surface State (Without Catheter Correction)
[q_array, u_array, so3_surf] = rotcorr.extract_surface_state(...
    A_out, processed_matrices, surface_vol);

% Visualize surface QU plane
figure('Name', 'Surface QU Without Catheter Correction');
scan_pos = 1:size(q_array, 1);   % position within the scan, for color
scatter(q_array(:,1), u_array(:,1), 36, scan_pos, 'filled');
colormap(gca, cool);
cb = colorbar; cb.Label.String = 'Scan angle (A-line number)';
xlabel('Q'); ylabel('U');
title('Surface retardance in the QU plane (without catheter correction)');
axis equal; grid on;
xlim([-2*pi 2*pi]); ylim([-2*pi 2*pi]);

%% 4. Apply the Static Correction (L)
fprintf('Applying the static correction (L)...\n');
[Jcorr_L, processed_L] = rotcorr.apply_L_correction(...
    Jcorr, so3_surf, det_mag, hh);

% Retardance vectors after the static correction
A_out_L = shared.decomposeRot(processed_L);
cumul_ret_L = squeeze(sqrt(sum(A_out_L.^2)));

figure('Name', 'Cumulative Retardance After Static Correction');
imagesc(cumul_ret_L(:,:,1));
cb = colorbar; cb.Label.String = 'Cumulative round-trip retardance (rad)'; clim([0 pi]);
title('After static correction (L)');

%% 5. Re-Extract Surface State (After Static Correction)
% The surface Q and U have changed after the static correction. The
% scan-angle-dependent correction needs the new values.
[q_array_L, u_array_L, so3_surf_L] = rotcorr.extract_surface_state(...
    A_out_L, processed_L, surface_vol);

figure('Name', 'Surface QU After Static Correction');
scatter(q_array_L(:,1), u_array_L(:,1), 36, scan_pos, 'filled');
colormap(gca, cool);
cb = colorbar; cb.Label.String = 'Scan angle (A-line number)';
xlabel('Q'); ylabel('U');
title('Surface retardance in the QU plane (after static correction)');
axis equal; grid on;
xlim([-2*pi 2*pi]); ylim([-2*pi 2*pi]);

%% 6. Apply the Scan-Angle-Dependent Correction
fprintf('Applying the scan-angle-dependent correction...\n');
[R_rt_V, processed_V] = rotcorr.apply_V_correction(...
    Jcorr_L, q_array_L, u_array_L, det_mag, hh);

A_out_V = shared.decomposeRot(processed_V);
cumul_ret_V = squeeze(sqrt(sum(A_out_V.^2)));

figure('Name', 'Cumulative Retardance After Full Correction');
imagesc(cumul_ret_V(:,:,1));
cb = colorbar; cb.Label.String = 'Cumulative round-trip retardance (rad)'; clim([0 pi]);
title('After full correction');

%% 7. Verify: Surface Should Be Near Zero
[q_array_V, u_array_V, ~] = rotcorr.extract_surface_state(...
    A_out_V, processed_V, surface_vol);

figure('Name', 'Surface QU After Full Correction');
scatter(q_array_V(:,1), u_array_V(:,1), 36, scan_pos, 'filled');
colormap(gca, cool);
cb = colorbar; cb.Label.String = 'Scan angle (A-line number)';
xlabel('Q'); ylabel('U');
title('Surface retardance in the QU plane (after full correction)');
axis equal; grid on;
xlim([-2*pi 2*pi]); ylim([-2*pi 2*pi]);

%% 8. Compare Before/After
figure('Name', 'Comparison', 'Position', [100 100 1200 400]);
subplot(1,3,1);
cumul_ret_0 = squeeze(sqrt(sum(A_out.^2, 1, 'omitnan')));
imagesc(cumul_ret_0(:,:,1));
cb = colorbar; cb.Label.String = 'Cumulative round-trip retardance (rad)'; clim([0 pi]);
title('Without catheter correction');

subplot(1,3,2);
imagesc(cumul_ret_L(:,:,1));
cb = colorbar; cb.Label.String = 'Cumulative round-trip retardance (rad)'; clim([0 pi]);
title('After static correction (L)');

subplot(1,3,3);
imagesc(cumul_ret_V(:,:,1));
cb = colorbar; cb.Label.String = 'Cumulative round-trip retardance (rad)'; clim([0 pi]);
title('After full correction');

fprintf('Catheter correction complete.\n');
