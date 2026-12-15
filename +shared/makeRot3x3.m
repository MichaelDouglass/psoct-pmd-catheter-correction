function out = makeRot3x3(omega, dim)
%MAKEROT3X3 Rotation matrix from a rotation vector
%
%   out = shared.makeRot3x3(omega)
%   out = shared.makeRot3x3(omega, dim)
%
%   Converts a rotation vector (direction = rotation axis, length =
%   rotation angle in rad) into a 3 x 3 rotation matrix using Rodrigues'
%   formula. Used to represent retardance vectors as SO(3) matrices.
%
%   INPUTS
%       omega  [3 x N]  Rotation vector
%       dim    Dimension that holds the 3 components (default 1)
%
%   OUTPUT
%       out  [3 x 3 x N]  Rotation matrix
%
%   CREDIT
%   Polarization processing algorithm from the MGH Wellman Center for
%   Photomedicine.

if nargin < 2 || isempty(dim)
    dim = 1;
end

dimOmegaIn = size(omega);
oo = setdiff(1:numel(dimOmegaIn), dim);
omega = permute(omega, [dim, oo]);

ret = sqrt(sum(omega.^2, 1));
PA = omega./ret;  % enforce unitary rotation axis

K = cat(1, zeros(1, prod(dimOmegaIn(oo))), PA(3,:), -PA(2,:), -PA(3,:), ...
        zeros(1, prod(dimOmegaIn(oo))), PA(1,:), PA(2,:), -PA(1,:), ...
        zeros(1, prod(dimOmegaIn(oo))));
KK = cat(1, PA(1,:).^2-1, PA(1,:).*PA(2,:), PA(1,:).*PA(3,:), ...
         PA(1,:).*PA(2,:), PA(2,:).^2-1, PA(2,:).*PA(3,:), ...
         PA(1,:).*PA(3,:), PA(2,:).*PA(3,:), PA(3,:).^2-1);

inds = find(ret == 0);

out = reshape(K.*sin(ret(1,:)) + KK.*(1-cos(ret(1,:))) + [1,0,0,0,1,0,0,0,1]', ...
              [3, 3, dimOmegaIn(oo)]);

if ~isempty(inds)
    out(:,:,inds) = repmat(eye(3), [1, 1, numel(inds)]);
end

end
