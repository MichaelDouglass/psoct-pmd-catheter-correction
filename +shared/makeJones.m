function Jout = makeJones(r, d)
%MAKEJONES Jones matrix from retardance and diattenuation vectors
%
%   Jout = shared.makeJones(r)
%   Jout = shared.makeJones(r, d)
%
%   Builds the general Jones matrix with unit determinant
%
%       J = exp(f(1)*s1 + f(2)*s2 + f(3)*s3),   f = (d - 1i*r)/2,
%
%   where s1, s2, s3 are the Pauli matrices of Eq. (B4) of the manuscript.
%   Inverse of shared.JonesDecomp.
%
%   INPUTS
%       r  [3 x N]  Retardance vector
%       d  [3 x N]  Diattenuation vector (default: zeros)
%
%   OUTPUT
%       Jout  [2 x 2 x N]  Jones matrix
%
%   CREDIT
%   Polarization processing algorithm from the MGH Wellman Center for
%   Photomedicine.

if nargin < 2 || isempty(d)
    d = zeros(size(r));
end

dim = size(r);

f = (d - 1i*r)/2;
c = sqrt(sum(f.^2));

sinch = sinh(c)./c;
sinch(c==0) = 1;
Jout = bsxfun(@times, [1;0;0;1], cosh(c(:,:))) + ...
       sinch(:,:).*(bsxfun(@times, [1;0;0;-1], f(1,:)) + ...
                    bsxfun(@times, [0;1;1;0], f(2,:)) + ...
                    bsxfun(@times, [0;1i;-1i;0], f(3,:)));

if numel(r) == 3
    Jout = reshape(Jout, [2, 2]);
else
    Jout = reshape(Jout, [2, 2, dim(2:end)]);
end

end
