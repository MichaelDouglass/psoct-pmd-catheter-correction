function [r, d] = JonesDecomp(J, polar)
%JONESDECOMP Retardance and diattenuation vectors of a Jones matrix
%
%   [r, d] = shared.JonesDecomp(J)
%   [r, d] = shared.JonesDecomp(J, polar)
%
%   Matrix logarithm of a Jones matrix after normalization to unit
%   determinant (manuscript Appendix B): the vectors r and d for which
%   shared.makeJones(r, d) reproduces J up to a scalar factor. With
%   polar = true, the retarder and the diattenuator of the polar
%   decomposition are returned instead.
%
%   INPUTS
%       J      [2 x 2 x N]  Jones matrix
%       polar  Use the polar decomposition (default false)
%
%   OUTPUTS
%       r  [3 x N]  Retardance vector
%       d  [3 x N]  Diattenuation vector
%
%   CREDIT
%   Polarization processing algorithm from the MGH Wellman Center for
%   Photomedicine.

dim = size(J);

if numel(dim) <= 2
    dim(3) = 1;
end

if nargin < 2
    polar = false;
end

if ~polar
    detJ = sqrt(J(1,1,:).*J(2,2,:) - J(2,1,:).*J(1,2,:));
    J = J(:,:,:)./detJ;
    q = cat(1, (J(1,1,:)-J(2,2,:)), (J(2,1,:)+J(1,2,:)), (-1i*J(2,1,:)+1i*J(1,2,:)))/2;
    tr = (J(1,1,:) + J(2,2,:))/2;
    c = acosh(tr);
    csin = c./sinh(c);
    csin(c==0) = 1;
    f = 2*q.*csin;
    r = reshape(-imag(f), [3, dim(3:end)]);
    d = reshape(real(f), [3, dim(3:end)]);
else
    detJ = sqrt(J(1,1,:).*J(2,2,:) - J(2,1,:).*J(1,2,:));
    J = J(:,:,:)./detJ;
    [~, d] = shared.JonesDecomp(pagemtimes(pagectranspose(J), J));
    d = d/2;
    r = shared.JonesDecomp(pagemtimes(J, shared.makeJones(zeros(size(d)), -d)));
    r = reshape(r, [3, dim(3:end)]);
    d = reshape(d, [3, dim(3:end)]);
end

end
