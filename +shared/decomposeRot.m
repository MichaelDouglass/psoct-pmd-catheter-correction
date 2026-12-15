function [AOut, varargout] = decomposeRot(Min, exact)
%DECOMPOSEROT Rotation vector of a rotation matrix
%
%   [AOut, ret, pa] = shared.decomposeRot(Min)
%   [AOut, ret, pa] = shared.decomposeRot(Min, exact)
%
%   Inverse of shared.makeRot3x3. The rotation angle is between 0 and pi.
%   With exact = true, rotation angles close to pi, where the standard
%   formula loses precision, are handled separately.
%
%   INPUTS
%       Min    [3 x 3 x N] or [9 x N]  Rotation matrix
%       exact  Use the numerically stable decomposition (default true)
%
%   OUTPUTS
%       AOut  [3 x N]  Rotation vector
%       ret   Rotation angle in rad (optional)
%       pa    Rotation axis (optional)
%
%   CREDIT
%   Polarization processing algorithm from the MGH Wellman Center for
%   Photomedicine.

if nargin < 2
    exact = true;
end

dim = size(Min);
if dim(1) == 3
    if numel(dim) > 2
        Min = reshape(Min, [9, dim(3:end)]);
    else
        Min = Min(:);
    end
    dim = size(Min);
end

% Rotation angle from the trace: tr(R) = 1 + 2*cos(theta)
retloc = real(acos(sum(Min([1,5,9],:,:,:), 1)/2 - 1/2));

if exact
    % Standard formula: axis from antisymmetric part
    paloc = Min([6,7,2],:,:,:) - Min([8,3,4],:,:,:);
    
    % Handle cases where ret approaches pi (antisymmetric part vanishes)
    mm = (pi - retloc) < eps^0.125;
    if sum(mm(:)) > 0
        pa1 = sqrt(max((Min(1,mm) - cos(retloc(1,mm)))./(1-cos(retloc(1,mm))), 0));
        pa2 = sqrt(max((Min(5,mm) - cos(retloc(1,mm)))./(1-cos(retloc(1,mm))), 0));
        pa3 = sqrt(max((Min(9,mm) - cos(retloc(1,mm)))./(1-cos(retloc(1,mm))), 0));
        
        temp1 = (Min(1:3,mm) - [1;0;0]).*pa1;
        temp2 = (Min(4:6,mm) - [0;1;0]).*pa2;
        temp3 = (Min(7:9,mm) - [0;0;1]).*pa3;
        
        [~, mp] = min(cat(1, sum((temp1 + temp2 + temp3).^2, 1), ...
                            sum((-temp1 + temp2 + temp3).^2, 1), ...
                            sum((temp1 - temp2 + temp3).^2, 1), ...
                            sum((temp1 + temp2 - temp3).^2, 1)), [], 1);
        ss1 = 2*(mp~=2) - 1;
        ss2 = 2*(mp~=3) - 1;
        ss3 = 2*(mp~=4) - 1;
        patemp = cat(1, pa1.*ss1, pa2.*ss2, pa3.*ss3);
        
        [~, mp] = min(cat(1, sum((paloc(:,mm) - patemp).^2, 1), ...
                            sum((paloc(:,mm) + patemp).^2, 1)), [], 1);
        patemp(:, mp==2) = -patemp(:, mp==2);
        
        paloc(repmat(mm, [3,1])) = patemp;
    end
    paloc = paloc./sqrt(sum(paloc.^2, 1));
    paloc(repmat(retloc==0, [3,1])) = 0;
else
    paloc = 1/2./(sin(retloc)+1e-9).*cat(1, (Min(6,:,:,:)-Min(8,:,:,:)), ...
                                             (Min(7,:,:,:)-Min(3,:,:,:)), ...
                                             (Min(2,:,:,:)-Min(4,:,:,:)));
end

AOut = paloc.*retloc;

if nargout > 1
    varargout{1} = retloc;
end
if nargout > 2
    varargout{2} = paloc;
end

end
