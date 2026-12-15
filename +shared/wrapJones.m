function [rrout, ddout] = wrapJones(r, d)
%WRAPJONES Shortest representation of retardance and diattenuation vectors
%
%   [rrout, ddout] = shared.wrapJones(r, d)
%
%   Removes whole multiples of 2*pi from the length of the complex vector
%   q = r + 1i*d, along its own direction, so that it is as short as
%   possible (manuscript Appendix B). Each shift by 2*pi changes the sign
%   of the corresponding Jones matrix, so the result represents the same
%   Jones matrix up to a global sign.
%
%   INPUTS
%       r  [3 x N]  Retardance vector
%       d  [3 x N]  Diattenuation vector
%
%   OUTPUTS
%       rrout  [3 x N]  Shortest retardance vector
%       ddout  [3 x N]  Shortest diattenuation vector
%
%   CREDIT
%   Polarization processing algorithm from the MGH Wellman Center for
%   Photomedicine.

q = r + 1i*d;
s = sqrt(sum(q.^2,1));
m = -round(real(s)/2/pi);

% avoid division by 0 for zero vector
mask = s==0;
s(mask) = 1;
qn = q./s;

qout = q + 2*pi*qn.*m;

rrout = real(qout);
ddout = imag(qout);

end
