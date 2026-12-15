function r = unwrapOA1D(Rin)
%ROTCORR.UNWRAPOA1D Unwrap the rotation vectors of a sequence of SO(3) matrices
%
%   r = rotcorr.unwrapOA1D(Rin)
%
%   A rotation by theta about an axis n and a rotation by 2*pi - theta
%   about -n are the same matrix. For each matrix in the sequence, this
%   function selects the rotation vector that continues the previous one,
%   so that the vectors vary continuously across A-lines. Used for the
%   catheter window surface in rotcorr.apply_L_correction.
%
%   INPUT
%       Rin  [3 x 3 x N]  SO(3) matrices
%
%   OUTPUT
%       r  [3 x N]  Unwrapped rotation vectors
%
%   CREDIT
%   Polarization processing algorithm from the MGH Wellman Center for
%   Photomedicine.

dim = size(Rin);
dim = dim(2:end);

% Eliminate additional dimensions if present
Rin = Rin(:,:,:,:);

% Get rotation vector
r = shared.decomposeRot(Rin);
Rsqinv = shared.makeRot3x3(-r/2);

% Generate zeros to concatenate
dd = dim;
dd(2) = 1;
zz = zeros(dd);
mx = cat(2, zz, shared.decomposeRot(pagemtimes(Rsqinv(:,:,1:end-1,:), ...
                                         pagemtimes(Rin(:,:,2:end,:), ...
                                                    Rsqinv(:,:,1:end-1,:)))));
dd = cat(2, zz, r(:,2:end,:) - r(:,1:end-1,:));

cp = (sum(mx.*dd, 1)./sqrt(sum(mx.^2, 1))./sqrt(sum(dd.^2, 1)));
mm = mod(cumsum(cp < 0, 2), 2) > 0;

% 2*pi wrapped version
rw = r - 2*pi*r./sqrt(sum(r.^2, 1));

r(:, mm) = rw(:, mm);

r = reshape(r, dim);

end
