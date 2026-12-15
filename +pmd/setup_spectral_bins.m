function bins = setup_spectral_bins(n_k, N_total)
%PMD.SETUP_SPECTRAL_BINS Overlapping spectral bins for the PMD compensation
%
%   bins = pmd.setup_spectral_bins(n_k, N_total)
%
%   Lays out N_total Hann windows with 50% overlap across the n_k spectral
%   samples (manuscript Section 2.3).
%
%   INPUTS
%       n_k      Number of spectral samples per A-line
%       N_total  Number of spectral bins (default 5)
%
%   OUTPUT
%       bins  struct with fields
%             .windows         [n_k x N_total]  Hann window of each bin
%             .peak_index      [1 x N_total]  Center sample of each bin
%             .window_length   Length of each window (samples)
%             .overlap_length  Shift between adjacent windows (samples)
%             .N_total         Number of bins

    arguments
        n_k     (1,1) {mustBePositive, mustBeInteger}
        N_total (1,1) {mustBePositive, mustBeInteger} = 5
    end

    % Window length formula: with N_total bins and 50% overlap,
    % we need the windows to span the full spectrum.
    % Total span = overlap_length * (N_total + 1) = window_length/2 * (N_total + 1)
    % Setting this equal to n_k gives: window_length = 2 * n_k / (N_total + 1)
    window_length = floor(2 * n_k / (N_total + 1));
    overlap_length = floor(window_length / 2);

    % Pre-allocate outputs
    windows = zeros(n_k, N_total);
    peak_index = zeros(1, N_total);

    for i_bin = 1:N_total
        % Create a single Hanning window of the right length
        w = hann(window_length);

        % Position it in the spectrum with 50% overlap from the previous bin
        start_ind = (i_bin - 1) * overlap_length + 1;
        end_ind = min(start_ind + window_length - 1, n_k);

        % Place the window (may be truncated at the edge of the spectrum)
        window_col = zeros(n_k, 1);
        window_col(start_ind:end_ind) = w(1:(end_ind - start_ind + 1));
        windows(:, i_bin) = window_col;

        % Record the peak location (center of this bin)
        [~, pk] = max(window_col);
        peak_index(i_bin) = pk;
    end

    % Package into struct
    bins.windows = windows;
    bins.peak_index = peak_index;
    bins.window_length = window_length;
    bins.overlap_length = overlap_length;
    bins.N_total = N_total;
end
