function [Jcorr_L, processed_L] = apply_L_correction(...
    Jcorr, so3_surf, det_mag, filter_kernel)
%ROTCORR.APPLY_L_CORRECTION Remove the static catheter retardance L
%
%   [Jcorr_L, processed_L] = rotcorr.apply_L_correction(...
%       Jcorr, so3_surf, det_mag, filter_kernel)
%
%   Estimates the static linear retarder L from the catheter window surface
%   and removes it from the Jones matrices (manuscript Section 2.4,
%   Eqs. 1-3).
%
%   INPUTS
%       Jcorr          [2 x 2 x Nz x N_alines x N_frames]  PMD-corrected Jones matrices
%       so3_surf       [3 x 3 x N_alines x N_frames]  Filtered SO(3) matrices at the surface
%       det_mag        [Nz x N_alines x N_frames]  Filter weights
%       filter_kernel  [Nz_kern x Nx_kern]  2D filter kernel
%
%   OUTPUTS
%       Jcorr_L      [2 x 2 x Nz x N_alines x N_frames]  Jones matrices with L removed
%       processed_L  [3 x 3 x Nz x N_alines x N_frames]  Filtered SO(3) retardance after L,
%                    used to read the surface state for rotcorr.apply_V_correction

    N_frames = size(so3_surf, 4);

    % SO(3) copy of the round-trip retardance of the input (diattenuation
    % is not represented in SO(3)).
    [r, d] = shared.JonesDecomp(Jcorr);
    [r, ~] = shared.wrapJones(r, d);
    R_rt = shared.makeRot3x3(r);
    clear r d

    RC = zeros(size(R_rt));
    Jcorr_L = zeros(size(Jcorr), 'like', Jcorr);

    for frame_num = 1:N_frames
        % Filtered surface matrices of this frame, one per A-line
        L_matrices = squeeze(so3_surf(:, :, :, frame_num));

        % ---- Estimate L ----
        fun = @(x) rotcorr.findL1(x, L_matrices);
        start = double(mean(rotcorr.unwrapOA1D(L_matrices), 2) / 2);
        xopt = fminsearch(fun, start);

        % Corrected surface vectors, to check the branch
        [~, rC] = fun(xopt);
        phi = unwrap(atan2(rC(2,:), rC(1,:)));

        % ---- Resolve the branch ----
        if mean(diff(phi)) < 0
            xopt_corrected = -xopt + pi * xopt / norm(xopt);
        else
            xopt_corrected = -xopt;
        end

        % ---- Apply inv(L): SO(3) copy (for the surface state) ----
        Linv = shared.makeRot3x3(xopt_corrected);
        RC(:, :, :, :, frame_num) = pagemtimes(Linv, ...
            pagemtimes(R_rt(:, :, :, :, frame_num), Linv));

        % ---- Apply inv(L): Jones matrices (the correction itself, Eq. 3) ----
        Linv_jones = shared.makeJones(xopt_corrected);
        Jcorr_L(:, :, :, :, frame_num) = pagemtimes(Linv_jones, ...
            pagemtimes(Jcorr(:, :, :, :, frame_num), Linv_jones));
    end
    clear R_rt

    % Project the SO(3) copy back onto SO(3), keeping the round-trip symmetry
    R_rt_L = shared.projectToSO3(RC, true);
    clear RC

    % Weighted spatial filter + SO(3) projection
    weighted = R_rt_L .* repmat(permute(det_mag, [4, 5, 1, 2, 3]), [3, 3, 1, 1, 1]);
    processed_L = imfilter(weighted, shiftdim(filter_kernel, -2), 'circular');
    processed_L = shared.projectToSO3(processed_L, true);
end
