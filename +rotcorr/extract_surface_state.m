function [q_array, u_array, so3_surf] = extract_surface_state(...
    A_out, processed_matrices, surface_vol)
%ROTCORR.EXTRACT_SURFACE_STATE Retardance at the catheter window surface
%
%   [q_array, u_array, so3_surf] = rotcorr.extract_surface_state(...
%       A_out, processed_matrices, surface_vol)
%
%   Reads the round-trip retardance at the catheter window surface (z = 0)
%   for each A-line: the catheter contribution of Eq. (2) of the manuscript
%   (Section 2.4). Q and U are unwrapped across A-lines.
%
%   INPUTS
%       A_out               [3 x Nz x N_alines x N_frames]  Retardance vectors
%       processed_matrices  [3 x 3 x Nz x N_alines x N_frames]  Filtered SO(3) matrices
%       surface_vol         [N_alines x N_frames]  Depth index of the surface
%
%   OUTPUTS
%       q_array, u_array  [N_alines x N_frames]  Q and U at the surface (unwrapped)
%       so3_surf          [3 x 3 x N_alines x N_frames]  SO(3) matrix at the surface

    N_alines = size(A_out, 3);
    N_frames = size(A_out, 4);

    q_array = zeros(N_alines, N_frames);
    u_array = zeros(N_alines, N_frames);
    so3_surf = zeros(3, 3, N_alines, N_frames);

    for frame_num = 1:N_frames
        for line = 1:N_alines
            z_idx = surface_vol(line, frame_num);

            % Extract Q and U at the surface pixel
            q_array(line, frame_num) = A_out(1, z_idx, line, frame_num);
            u_array(line, frame_num) = A_out(2, z_idx, line, frame_num);

            % Extract the full SO(3) matrix at the surface
            so3_surf(:, :, line, frame_num) = squeeze( ...
                processed_matrices(:, :, z_idx, line, frame_num));
        end

        % Unwrap Q and U across A-lines (within each frame)
        % unwrap removes jumps larger than pi between adjacent A-lines by adding
        % multiples of 2*pi.
        q_array(:, frame_num) = unwrap(q_array(:, frame_num));
        u_array(:, frame_num) = unwrap(u_array(:, frame_num));
    end
end
