function Rout = projectToSO3(Min, boolDSym)
%PROJECTTOSO3 Nearest rotation matrix to a 3 x 3 matrix
%
%   Rout = shared.projectToSO3(Min)
%   Rout = shared.projectToSO3(Min, boolDSym)
%
%   Projects each 3 x 3 matrix onto SO(3) using its singular value
%   decomposition. Used after spatial filtering, which does not preserve
%   rotation matrices (manuscript Section 2.4). With boolDSym = true, the
%   input is treated as a D-transpose-symmetric (round-trip) matrix, for
%   which the solution diag([-1, -1, 1]) must be avoided.
%
%   INPUTS
%       Min       [3 x 3 x N]  Input matrices
%       boolDSym  Handle round-trip symmetric matrices (default false)
%
%   OUTPUT
%       Rout  [3 x 3 x N]  Rotation matrices
%
%   CREDIT
%   Polarization processing algorithm from the MGH Wellman Center for
%   Photomedicine.

if nargin < 2
    boolDSym = false;
end

dim = size(Min);

% Take SVD of input matrix
[u, d, v] = pagesvd(Min, 'vector');

% Compute matrix determinant sign
mdet = sign(Min(1,1,:).*Min(2,2,:).*Min(3,3,:) + ...
            Min(2,1,:).*Min(3,2,:).*Min(1,3,:) + ...
            Min(3,1,:).*Min(1,2,:).*Min(2,3,:) - ...
            Min(3,1,:).*Min(2,2,:).*Min(1,3,:) - ...
            Min(1,1,:).*Min(3,2,:).*Min(2,3,:) - ...
            Min(2,1,:).*Min(1,2,:).*Min(3,3,:));
dd = [ones(size(mdet)); ones(size(mdet)); mdet];

if boolDSym
    S = pagemtimes(pagetranspose(u), [1;1;-1].*v);
    mm = (S(1,1,:) + S(2,2,:) + S(3,3,:).*mdet) < -2;
    dd(2:3, 1, mm) = -dd(2:3, 1, mm);
end

Rout = reshape(pagemtimes(u(:,:,:), dd.*pagetranspose(v(:,:,:))), dim);

end
