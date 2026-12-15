function [err, oacenter] = findL1(params, Mcath)
%ROTCORR.FINDL1 Cost function for estimating the static catheter retardance L
%
%   [err, oacenter] = rotcorr.findL1(params, Mcath)
%
%   Removes a trial linear retarder from the SO(3) matrices of the catheter
%   window surface and returns the variation of the remaining surface
%   retardance magnitude across A-lines. rotcorr.apply_L_correction
%   minimizes this cost (manuscript Section 2.4).
%
%   INPUTS
%       params  [Q; U] retardance of the trial linear retarder (a third
%               element, if present, is ignored)
%       Mcath   [3 x 3 x N_alines]  Filtered SO(3) matrices at the surface
%
%   OUTPUTS
%       err       1 - mean(cos(ret - mean(ret))), with ret the surface
%                 retardance magnitude after removing the trial retarder
%       oacenter  [3 x N_alines]  Surface retardance vectors after removing
%                 the trial retarder
%
%   CREDIT
%   Polarization processing algorithm from the MGH Wellman Center for
%   Photomedicine.

N = size(Mcath, 3);

% Compensates Mcath with L1inv, which is a linear retarder (V=0)
L1inv = shared.makeRot3x3(-[params(1); params(2); 0]);
Mcomp = pagemtimes(L1inv, pagemtimes(Mcath, L1inv));

oacenter = rotcorr.unwrapOA1D(Mcomp);
ret = sqrt(sum(oacenter.^2, 1));

% If the mean retardance exceeds pi, shift to the other 2*pi branch
if mean(ret) > pi
    oacenter = oacenter - 2*pi*oacenter./sqrt(sum(oacenter.^2, 1));
    ret = sqrt(sum(oacenter.^2, 1));
end

% Circular mean of retardance
mret = atan2(mean(sin(real(ret))), mean(cos(real(ret))));

% Error: 1 - mean(cos(ret - mean(ret)))
% This is 0 when all retardances are identical, >0 otherwise
err = 1 - mean(cos(ret - mret));

end
