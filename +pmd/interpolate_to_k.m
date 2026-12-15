function [C_k, Q_k, gen] = interpolate_to_k(C_bins, Q_bins, bins, n_depth, poly_order)
%PMD.INTERPOLATE_TO_K Interpolate the per-bin corrections to every wavenumber
%
%   [C_k, Q_k, gen] = pmd.interpolate_to_k(C_bins, Q_bins, bins, n_depth, poly_order)
%
%   Unwraps the generators of the symmetrizing matrices C and the alignment
%   matrices Q across the spectral bins (pmd.unwrapJones1D) and interpolates
%   them to every wavenumber sample (manuscript Section 2.3, Appendix B).
%   The generators of C are fitted with a polynomial, those of Q with a
%   cubic spline.
%
%   INPUTS
%       C_bins      [2 x 2 x N_bins]  from pmd.extract_bin_corrections
%       Q_bins      [2 x 2 x 1 x N_bins]  from pmd.alignToCentralBinFullJones
%       bins        struct from pmd.setup_spectral_bins
%       n_depth     size(JJ, 3) of the Jones array to be corrected
%       poly_order  Polynomial order for C (default 5; at most N_bins - 1)
%
%   OUTPUTS
%       C_k, Q_k  [2 x 2 x n_depth]  Corrections at every wavenumber sample
%       gen       struct with the unwrapped generators (.r_p, .d_p, .r_q, .d_q)
%                 and the bin centers (.bin_peak_index)

    arguments
        C_bins      (2,2,:) double
        Q_bins      double
        bins        struct
        n_depth     (1,1) {mustBePositive, mustBeInteger}
        poly_order  (1,1) {mustBePositive, mustBeInteger} = 5
    end

    N_total = bins.N_total;
    if N_total < 2
        error('pmd:interpolate_to_k:TooFewBins', ...
            'At least 2 spectral bins are needed to interpolate across the spectrum.');
    end

    % ---- Unwrap the generators across the bins (Appendix B) ----
    [r_p, d_p] = pmd.unwrapJones1D(C_bins);
    [r_q, d_q] = pmd.unwrapJones1D(reshape(Q_bins, 2, 2, []));

    % ---- Bin centers on the n_depth-sample wavenumber axis ----
    % Same window layout as setup_spectral_bins, with n_depth instead of n_k.
    window_length_JJ = floor(2 * n_depth / (N_total + 1));
    overlap_length_JJ = floor(window_length_JJ / 2);

    bin_peak_index = zeros(1, N_total);
    for i_bin = 1:N_total
        w = hann(window_length_JJ);
        start_ind = (i_bin - 1) * overlap_length_JJ + 1;
        end_ind = min(start_ind + window_length_JJ - 1, n_depth);

        window = zeros(1, n_depth);
        window(start_ind:end_ind) = w(1:(end_ind - start_ind + 1));
        [~, pk] = max(window(start_ind:end_ind));
        bin_peak_index(i_bin) = start_ind + pk - 1;
    end

    % ---- Polynomial through the generators of C ----
    order_used = min(poly_order, N_total - 1);
    r_k = zeros(3, n_depth);
    d_k = zeros(3, n_depth);
    k_points = 1:n_depth;

    for dim = 1:3
        r_k(dim, :) = polyval(polyfit(bin_peak_index, r_p(dim, :), order_used), k_points);
        d_k(dim, :) = polyval(polyfit(bin_peak_index, d_p(dim, :), order_used), k_points);
    end

    % ---- Cubic spline through the generators of Q ----
    rq_k = zeros(3, n_depth);
    dq_k = zeros(3, n_depth);
    for dim = 1:3
        rq_k(dim, :) = spline(bin_peak_index, r_q(dim, :), k_points);
        dq_k(dim, :) = spline(bin_peak_index, d_q(dim, :), k_points);
    end

    % ---- Back to Jones matrices ----
    C_k = shared.makeJones(r_k, d_k);     % symmetrizing correction
    Q_k = shared.makeJones(rq_k, dq_k);   % alignment (retardance and diattenuation)

    gen.r_p = r_p;
    gen.d_p = d_p;
    gen.r_q = r_q;
    gen.d_q = d_q;
    gen.bin_peak_index = bin_peak_index;
end
