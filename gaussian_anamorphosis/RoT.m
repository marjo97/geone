%% Function: RoT - Rule of Thumb Bandwidth Estimation
% Computes Silverman's Rule of Thumb for optimal bandwidth selection
% in kernel density estimation (KDE). The method provides a quick and
% effective way to determine the smoothing parameter based on the
% dataset's standard deviation and interquartile range (IQR).
%
% INPUT:
%   - TS: Input data (vector) for which bandwidth is estimated
%
% OUTPUT:
%   - h: Suggested bandwidth for KDE
%
% FORMULA:
%   h = 1.06 * A / (n^(1/5))
%   where A = min(std(TS), IQR(TS) / 1.34)
%
% USAGE EXAMPLE:
%   h = RoT(TS);
%
function [h] = RoT(TS)
    A = min([std(TS), iqr(TS) / 1.34]);
    n = length(TS);

    h = 1.06 * A / (n^(1/5));
end

