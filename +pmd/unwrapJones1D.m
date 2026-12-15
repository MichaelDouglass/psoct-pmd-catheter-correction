function [rout, dout] = unwrapJones1D(Jin, ind)
%PMD.UNWRAPJONES1D Unwrap the generators of a sequence of Jones matrices
%
%   [rout, dout] = pmd.unwrapJones1D(Jin)
%   [rout, dout] = pmd.unwrapJones1D(Jin, ind)
%
%   Unwraps the retardance and diattenuation vectors of a sequence of
%   general Jones matrices along the third dimension (see manuscript
%   Appendix B).
%
%   INPUTS
%       Jin  [2 x 2 x N]  General Jones matrices
%       ind  Index of the matrix whose vectors are kept in their shortest
%            representation; the others are unwrapped relative to it
%            (default: ceil(N/2))
%
%   OUTPUTS
%       rout  [3 x N]  Unwrapped retardance vectors
%       dout  [3 x N]  Unwrapped diattenuation vectors
%
%   CREDIT
%   Algorithm and implementation: Martin Villiger.

% default to central bin
if nargin<2
    ind = ceil(size(Jin,3)/2);
end

% find 'shortest' generator for Jin
[r,d] = shared.JonesDecomp(Jin);
[r,d] = shared.wrapJones(r,d);
qq = r + 1i*d;

% qq contains shortest generator vectors, size 3 x N
s = sqrt(sum(qq.^2,1));

J = shared.makeJones(r,d);
Jinv = shared.makeJones(-r,-d);
M = pagemtimes(J(:,:,2:end),Jinv(:,:,1:end-1));

% compute trace
w = squeeze(1/2*(M(1,1,:) + M(2,2,:)));

% Base-band wrapping events
crossing = find(real(w) < 0);

% Factor each base-band vector as qq = axis .* s.
% The bilinear product defines s. Its sign is initially arbitrary.
valid = find(s ~= 0);
axis = zeros(size(qq), 'like', qq);

if any(s == 0 & any(qq ~= 0, 1))
    error('unwrapJones1D:NullAxis', ...
        'A nonzero generator has zero bilinear norm.');
end

if ~isempty(valid)
    rawAxis = qq(:,valid) ./ s(valid);

    % Orient adjacent axes consistently, including across detected wraps.
    overlap = real(sum(conj(rawAxis(:,1:end-1)) .* rawAxis(:,2:end), 1));
    orientation = cumprod([1, 1 - 2*(overlap < 0)]);

    axis(:,valid) = rawAxis .* orientation;
    s(valid) = s(valid) .* orientation;

    % Exact identity samples have no measured axis. Use the preceding
    % valid axis, or the first valid axis for leading identity samples.
    source = zeros(1, size(qq,2));
    source(valid) = valid;
    source = cummax(source);
    source(source == 0) = valid(1);
    axis = axis(:,source);
end

% Only detected base-band crossings can change the winding order.
deltaK = zeros(1, size(qq,2)-1);
deltaK(crossing) = round(real(s(crossing) - s(crossing+1)) / (2*pi));

% Anchor the reference bin on its shortest branch.
k = [0, cumsum(deltaK)];
k = k - k(ind);

qqout = qq + axis .* (2*pi*k);
rout = real(qqout);
dout = imag(qqout);
