function [Q, Jcorr, errOut] = alignToCentralBinFullJones(Jin,mask)
%PMD.ALIGNTOCENTRALBINFULLJONES Align every spectral bin to the central bin
%
%   Q = pmd.alignToCentralBinFullJones(Jin, mask)
%   [Q, Jcorr, errOut] = pmd.alignToCentralBinFullJones(Jin, mask)
%
%   Finds, for each spectral bin p, the general Jones matrix Q_p that
%   minimizes Eq. (A1) of the manuscript (Appendix A), so that
%   Q_p.' * M_p * Q_p matches the central bin.
%
%   INPUTS
%       Jin   [2 x 2 x Nz x N_alines x N_bins]  Transpose-symmetric Jones matrices
%       mask  [Nz x N_alines] logical  Pixels that are used
%
%   OUTPUTS
%       Q       [2 x 2 x 1 x N_bins]  Alignment matrix per bin (central bin = identity)
%       Jcorr   Q.' * Jin * Q (optional)
%       errOut  [2 x N_bins]  Cost before and after the optimization (optional)
%
%   CREDIT
%   Algorithm and implementation: Martin Villiger, MGH Wellman Center for
%   Photomedicine, November 2025.

dim = size(Jin);
dim(end+1:5) = 1;          % size() drops trailing singletons: one bin, or one A-line
Nbins = dim(5);
indwc = ceil(Nbins/2);     % central bin = the reference

if nargin<2
    mask = true(dim(3),dim(4));
end
% Each pixel's Jones matrix as a 4 x 1 vector (column-wise vectorization,
% the arrow notation of Appendix A); keep the masked pixels only.
Jin = reshape(Jin,[4,1,dim(3)*dim(4),Nbins]);
Jm = Jin(:,1,mask(:),:);

% H: outer product vec(M_p) * vec(M_p)' of every pixel and bin, 4 x 4.
% Hnc: the same for the central bin, with M_q normalized to unit
% Frobenius norm (the M-hat of Appendix A).
H = Jm.*reshape(conj(Jm),[1,4,sum(mask(:)),Nbins]);
Hnc = H(:,:,:,indwc)./sum(abs(Jm(:,:,:,indwc)).^2,1);

% The two sums over pixels of Eq. (A5), per bin:
H1 = squeeze(sum(H,3));
H2 = squeeze(sum(reshape(Hnc,[16,1,sum(mask(:))]).*reshape(conj(H),[1,16,sum(mask(:)),Nbins]),3));

% P(x) is W(Q) = kron(Q.', Q.') of Eq. (A4): vec(Q.'*M*Q) = P * vec(M).
P = @(x)kron(shared.makeJones(x(1:3),x(4:6)).',shared.makeJones(x(1:3),x(4:6)).');
opt = optimset('MaxFunEvals',6*1000, 'MaxIter', 6*1000);

xopt = zeros([6 Nbins]);
fval = zeros([Nbins 1]);
Q = zeros([2 2 1 Nbins]);
errFin = zeros([1 Nbins]);

for indw = [indwc:-1:1, indwc+1:1:Nbins] % % % Starting at the center bin and working outwards
    % Cost function f(Q_p) of Eq. (A5): first term minus second term
    fun = @(x)real(reshape(H1(:,:,indw),[16,1])'*reshape(P(x)'*P(x),[16,1]) - reshape(H2(:,:,indw).',[1,256])*reshape(kron(P(x).',P(x)'),[256,1]));
    errInit(indw) = fun(zeros([6 1]));   % cost without any alignment

    % % % Starting at the center bin and working outwards
    if indw == indwc % center bin
        [xoptTemp,fvalTemp] = fminsearch(fun,zeros(6,1),opt);
    elseif indw < indwc
        [xoptTemp,fvalTemp] = fminsearch(fun,xopt(:,indw+1),opt);
    elseif indw > indwc
        [xoptTemp,fvalTemp] = fminsearch(fun,xopt(:,indw-1),opt);
    end
    xopt(:,indw) = xoptTemp;
    fval(indw) = fvalTemp;
    
    Q(:,:,indw) = shared.makeJones(xopt(1:3,indw),xopt(4:6,indw));
    errFin(1,indw) = fval(indw);
end
% The central bin is the reference: no alignment by definition.
Q(:,:,indwc) = eye(2);

if nargout>1
    Q = permute(Q,[1,2,4,5,3]);
    Q = reshape(Q, [2 2 1 Nbins]);
    Jin = reshape(Jin, [2 2 size(Jin,3) Nbins]);
    Jcorr = pagemtimes(pagetranspose(Q),pagemtimes(Jin,Q));
end

if nargout>2
    errOut = [errInit; errFin];
end
