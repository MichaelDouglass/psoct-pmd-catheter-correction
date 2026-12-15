function firstEdgeIndicesSmooth = findFirstEdgeInVolume(volume, thresh)
%FINDFIRSTEDGEINVOLUME First edge along depth in each A-line
%
%   surface = shared.findFirstEdgeInVolume(volume, thresh)
%
%   Finds the first Sobel edge along depth in each A-line of an intensity
%   volume and smooths the result across A-lines with a median filter.
%   Used to locate the catheter window surface (z = 0 in the manuscript,
%   Section 2.4).
%
%   INPUTS
%       volume  [Nz x N_alines x N_frames]  Intensity in dB
%       thresh  Sobel edge threshold
%
%   OUTPUT
%       surface  [N_alines x N_frames]  Depth index of the first edge

[numRows, numCols, numFrames] = size(volume);

firstEdgeIndices = NaN(numCols, numFrames);

for frameIdx = 1:numFrames
    edgeFrame = edge(squeeze(volume(:, :, frameIdx)), 'sobel', thresh);
    
    for colIdx = 1:numCols
        firstEdgeRow = find(edgeFrame(:, colIdx), 1, 'first');
        
        if ~isempty(firstEdgeRow)
            firstEdgeIndices(colIdx, frameIdx) = firstEdgeRow;
        else
            firstEdgeIndices(colIdx, frameIdx) = NaN;
        end
    end
end

firstEdgeIndicesSmooth = smoothEdgeIndices(firstEdgeIndices);

end

function smoothedIndices = smoothEdgeIndices(indices)
%SMOOTHEDGEINDICES Smooth edge indices with interpolation and median filter

for colIdx = 1:size(indices, 2)
    colData = indices(:, colIdx);
    colData = fillmissing(colData, 'linear');
    indices(:, colIdx) = colData;
end

windowSize = min(200, floor(size(indices, 1) / 5));
if windowSize < 3
    windowSize = 3;
end
smoothedIndices = medfilt2(indices, [windowSize, 1]);

end
