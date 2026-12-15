function Jcorr = apply_correction(JJ, C_k, Q_k)
%PMD.APPLY_CORRECTION Apply the PMD correction in the wavenumber domain
%
%   Jcorr = pmd.apply_correction(JJ, C_k, Q_k)
%
%   Applies Jcorr(k) = Q(k).' * C(k) * J(k) * Q(k) at every wavenumber and
%   enforces transpose symmetry (manuscript Section 2.3).
%
%   INPUTS
%       JJ        [2 x 2 x Nz x N_alines x N_frames]  Measured Jones matrices
%                 (depth is dimension 3)
%       C_k, Q_k  [2 x 2 x Nz]  from pmd.interpolate_to_k
%
%   OUTPUT
%       Jcorr  [2 x 2 x Nz x N_alines x N_frames]  PMD-corrected Jones matrices

    if size(C_k, 3) ~= size(JJ, 3) || size(Q_k, 3) ~= size(JJ, 3)
        error('pmd:apply_correction:SizeMismatch', ...
            'C_k and Q_k must have size(JJ,3) = %d samples along dimension 3.', size(JJ, 3));
    end

    % depth -> wavenumber, correct every wavenumber sample, wavenumber -> depth.
    % C_k and Q_k are [2 x 2 x Nz]; pagemtimes expands them over A-lines and frames.
    Jcorr_k = pagemtimes(pagetranspose(Q_k), ...
              pagemtimes(C_k, ...
              pagemtimes(ifft(JJ, [], 3), Q_k)));
    Jcorr = fft(Jcorr_k, [], 3);

    % Enforce transpose symmetry. The sum is twice the symmetric part; the
    % factor 2 is a global scale without effect on the polarization properties.
    Jcorr = Jcorr + pagetranspose(Jcorr);
end
