function [R_rt_V, processed_V] = apply_V_correction(...
    Jcorr_L, q_array, u_array, det_mag, filter_kernel)
%ROTCORR.APPLY_V_CORRECTION Remove the scan-angle-dependent catheter retardance
%
%   [R_rt_V, processed_V] = rotcorr.apply_V_correction(...
%       Jcorr_L, q_array, u_array, det_mag, filter_kernel)
%
%   Removes the scan-angle-dependent catheter contribution from the Jones
%   matrices, using the matrix square root of the surface signal
%   (manuscript Section 2.4, Eqs. 4-7).
%
%   INPUTS
%       Jcorr_L        [2 x 2 x Nz x N_alines x N_frames]  Jones matrices after
%                      rotcorr.apply_L_correction
%       q_array        [N_alines x N_frames]  Surface Q after L (unwrapped)
%       u_array        [N_alines x N_frames]  Surface U after L (unwrapped)
%       det_mag        [Nz x N_alines x N_frames]  Filter weights
%       filter_kernel  [Nz_kern x Nx_kern]  2D filter kernel
%
%   OUTPUTS
%       R_rt_V       [3 x 3 x Nz x N_alines x N_frames]  Corrected round-trip
%                    retardance as SO(3) matrices
%       processed_V  [same size]  Filtered and projected onto SO(3)

    N_alines = size(q_array, 1);
    N_frames = size(q_array, 2);

    % ---- Root Jones matrix at the surface, one per A-line (Eq. 6) ----
    root_J = zeros(2, 2, N_alines, N_frames);

    for frame_num = 1:N_frames
        % Half of the round-trip surface vector; V = 0 (linear retarder)
        root_vec = 1/2 * [q_array(:, frame_num)'; ...
                          u_array(:, frame_num)'; ...
                          zeros(1, N_alines)];
        root_J(:, :, :, frame_num) = shared.makeJones(root_vec);
    end

    % ---- Analytic inverse of each 2 x 2 root matrix ----
    det_rJ = root_J(1,1,:,:) .* root_J(2,2,:,:) - root_J(1,2,:,:) .* root_J(2,1,:,:);
    inv_root = cat(1, cat(2,  root_J(2,2,:,:), -root_J(1,2,:,:)), ...
                      cat(2, -root_J(2,1,:,:),  root_J(1,1,:,:))) ./ det_rJ;
    inv_root_T = pagetranspose(inv_root);

    % One matrix per A-line and frame, the same for all depths
    inv_root   = reshape(inv_root,   2, 2, 1, N_alines, N_frames);
    inv_root_T = reshape(inv_root_T, 2, 2, 1, N_alines, N_frames);

    % ---- Apply the correction to the Jones matrices (Eq. 7) ----
    J_Vcorr = pagemtimes(inv_root_T, pagemtimes(Jcorr_L, inv_root));

    % ---- Retardance of the corrected matrices, as SO(3) ----
    [r_V, d_V] = shared.JonesDecomp(J_Vcorr);
    [r_V, ~] = shared.wrapJones(r_V, d_V);
    R_rt_V = shared.makeRot3x3(r_V);

    % ---- Weighted spatial filter + SO(3) projection ----
    weighted = R_rt_V .* repmat(permute(det_mag, [4, 5, 1, 2, 3]), [3, 3, 1, 1, 1]);
    processed_V = imfilter(weighted, shiftdim(filter_kernel, -2), 'circular');
    processed_V = shared.projectToSO3(processed_V, true);
end
