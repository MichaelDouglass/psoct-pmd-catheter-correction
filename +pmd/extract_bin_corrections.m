function [C_bins, Jc_bins, mask, r_p, d_p] = extract_bin_corrections(...
    tomograms, coarse_crop, shiftPhase_mat, bins, ...
    snr_thresh, window_exclude, display_frame)
%PMD.EXTRACT_BIN_CORRECTIONS Symmetrizing correction matrix for each spectral bin
%
%   [C_bins, Jc_bins, mask, r_p, d_p] = pmd.extract_bin_corrections( ...
%       tomograms, coarse_crop, shiftPhase_mat, bins, ...
%       snr_thresh, window_exclude, display_frame)
%
%   For each spectral bin, finds the Jones matrix C that best restores
%   transpose symmetry of the round-trip Jones matrices (manuscript
%   Section 2.3).
%
%   INPUTS
%       tomograms       [n_k/2 x N_alines x N_frames x 2]  Complex tomograms of the
%                       two detection channels, positive depths, no spectral window
%       coarse_crop     [1 x Nz]  Depth indices to keep
%       shiftPhase_mat  [n_k/2 x N_alines x N_frames]  Phase ramp that registers the
%                       second input state
%       bins            struct from pmd.setup_spectral_bins
%       snr_thresh      SNR threshold in dB (default 10)
%       window_exclude  Rows excluded at the top of the image (default 60)
%       display_frame   Frame used to estimate C (default 1)
%
%   OUTPUTS
%       C_bins    [2 x 2 x N_bins]  Symmetrizing matrix per bin, unit determinant
%       Jc_bins   [2 x 2 x Nz x N_alines x N_bins]  Symmetrized Jones matrices
%       mask      [Nz x N_alines]  Pixels above snr_thresh (last bin)
%       r_p, d_p  [3 x N_bins]  Raw retardance and diattenuation vectors of C

    arguments
        tomograms       double
        coarse_crop     (1,:) {mustBeInteger}
        shiftPhase_mat  double
        bins            struct
        snr_thresh      (1,1) double = 10
        window_exclude  (1,1) {mustBeNonnegative, mustBeInteger} = 60
        display_frame   (1,1) {mustBePositive, mustBeInteger} = 1
    end

    N_total = bins.N_total;
    n_k = size(bins.windows, 1);
    Nz = length(coarse_crop);
    N_alines = size(tomograms, 2);
    N_frames = size(tomograms, 3);

    % Back to the spectral domain. Zero-padding the positive-depth
    % tomogram to n_k samples gives the complex spectrum of each channel.
    spectrum_1 = ifft(tomograms(:, :, :, 1), n_k, 1);
    spectrum_2 = ifft(tomograms(:, :, :, 2), n_k, 1);

    % Pre-allocate outputs
    r_p = zeros(3, N_total);
    d_p = zeros(3, N_total);
    C_bins = zeros(2, 2, N_total);
    Jc_bins = zeros(2, 2, Nz, N_alines, N_total);

    for i_bin = 1:N_total
        % ---- Window the spectrum, transform to depth ----
        % The tomogram contains only this bin's part of the spectrum. Its
        % axial resolution is reduced, but it is a measurement at (nearly)
        % one wavelength.
        spec_window = repmat(bins.windows(:, i_bin)', [N_alines, 1])';

        tom_bin = zeros(n_k, N_alines, N_frames, 2);
        for frame = 1:N_frames
            tom_bin(:, :, frame, 1) = fft(bsxfun(@times, spectrum_1(:, :, frame), spec_window), [], 1);
            tom_bin(:, :, frame, 2) = fft(bsxfun(@times, spectrum_2(:, :, frame), spec_window), [], 1);
        end
        tom_bin = tom_bin(1:end/2, :, :, :);   % positive depths only

        % ---- The four Jones matrix elements ----
        % First index = detection channel, second index = input state.
        % Input state 1 (tom11, tom21): direct crop.
        % Input state 2 (tom12, tom22): the depth-multiplexed copy, brought
        % onto the same pixels with the subpixel phase ramp shiftPhase_mat.
        tom11_bin = tom_bin(coarse_crop, :, :, 1);
        tom21_bin = tom_bin(coarse_crop, :, :, 2);

        tom12_bin = ifft(bsxfun(@times, fft(tom_bin(:, :, :, 1), [], 1), shiftPhase_mat), [], 1);
        tom12_bin = tom12_bin(coarse_crop, :, :);
        tom22_bin = ifft(bsxfun(@times, fft(tom_bin(:, :, :, 2), [], 1), shiftPhase_mat), [], 1);
        tom22_bin = tom22_bin(coarse_crop, :, :);

        % ---- Mask: pixels with sufficient signal ----
        % Noise floor = mean of the 10th percentile of each A-line (dB).
        intensity_bin = sqrt(abs(tom11_bin).^2 + abs(tom12_bin).^2 + ...
                             abs(tom21_bin).^2 + abs(tom22_bin).^2);
        noise_floor = mean(quantile(20*log10(abs(intensity_bin)), 0.1), 'all');
        intensity_dB = 20*log10(abs(intensity_bin(:, :, display_frame))) - noise_floor;

        mask = intensity_dB > snr_thresh;
        mask(1:window_exclude, :) = false;  % Exclude catheter window/glass

        % ---- Symmetrizing matrix C ----
        % Transpose symmetry, (C*J)12 = (C*J)21, is linear in C: w.' * v = 0
        % with w = [-C21; C11; -C22; C12]. Solved in the least-squares sense.
        % jj is the vectorized Jones matrix of every pixel,
        % v = [J11; J12; J21; J22], as a [4 x 1 x Nz x N_alines] array.
        jj = permute(cat(3, tom11_bin(:,:,display_frame), tom12_bin(:,:,display_frame), ...
                            tom21_bin(:,:,display_frame), tom22_bin(:,:,display_frame)), [3,4,1,2]);

        % Masked pixels are set to zero, so they add nothing to the sum.
        expanded_mask = repmat(permute(mask, [3, 4, 1, 2]), [size(jj, 1), size(jj, 2), 1, 1]);
        jj_masked = jj .* expanded_mask;

        % H = <v * v'>, a 4 x 4 Hermitian matrix (mean over all pixels;
        % the constant factor from the zeroed pixels does not matter).
        HH = mean(mean(pagemtimes(jj_masked, pagectranspose(jj_masked)), 3), 4);

        % Singular vector with the smallest singular value = conj(w)
        [u, ~, ~] = svd(HH);

        % w = conj(u(:,end)) = [-C21; C11; -C22; C12]
        % -> [C11; C21; C12; C22] = conj([u2; -u1; u4; -u3]), reshaped
        %    column-wise into the 2 x 2 matrix C.
        C = conj(reshape(u([2,1,4,3], end) .* [1;-1;1;-1], [2, 2]));
        C = C / sqrt(det(C));  % Normalize to unit determinant
        C_bins(:, :, i_bin) = C;

        % Raw generator of C, for inspection. The logarithm is multi-valued;
        % use pmd.unwrapJones1D(C_bins) for the vectors that are fitted.
        [r_cor, d_cor] = shared.JonesDecomp(C);
        r_p(:, i_bin) = r_cor;
        d_p(:, i_bin) = d_cor;

        % ---- Symmetrized Jones matrices of this bin ----
        % Apply C to every pixel of display_frame and add the transpose,
        % which removes the residual antisymmetric part. (The sum is twice
        % the symmetric part; the factor 2 is a global scale and has no
        % effect on the polarization properties.)
        JJ_bin = [shiftdim(tom11_bin(:,:,display_frame), -2), shiftdim(tom12_bin(:,:,display_frame), -2); ...
                  shiftdim(tom21_bin(:,:,display_frame), -2), shiftdim(tom22_bin(:,:,display_frame), -2)];
        Jc_bin = pagemtimes(C, JJ_bin);
        Jc_bin = Jc_bin + pagetranspose(Jc_bin);  % Enforce symmetry
        Jc_bins(:, :, :, :, i_bin) = Jc_bin;
    end
end
