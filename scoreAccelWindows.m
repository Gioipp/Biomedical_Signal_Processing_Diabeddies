% SCOREACCELWINDOWS - Window-based accelerometer motion assessment
% Computes a motion RMS score over non-overlapping windows of a
% three-axis accelerometer recording. Each axis is locally mean-centered
% to remove its baseline contribution.
% Returns the window midpoints and corresponding RMS scores.
% Windows containing invalid samples or irregular timing are assigned NaN.

function [windowTime, score] = scoreAccelWindows(A, t, Fs, windowSeconds)
    
    samplesPerWindow = round(windowSeconds * Fs);
    nWindows = floor(size(A, 1) / samplesPerWindow);
    
    score = nan(nWindows, 1);
    windowTime = nan(nWindows, 1);
    dtExpected = 1 / Fs;
    
    for k = 1:nWindows
    
        rows = (k - 1) * samplesPerWindow + (1:samplesPerWindow);
        W = A(rows, :);
        tw = t(rows);
    
        windowTime(k) = (tw(1) + tw(end)) / 2;
    
        regularTiming = all(abs(diff(tw) - dtExpected) <= dtExpected / 2);
    
        if ~regularTiming || any(~isfinite(W(:)))
            continue
        end
    
        D = W - mean(W, 1);
        score(k) = sqrt(mean(sum(D.^2, 2)));

end
