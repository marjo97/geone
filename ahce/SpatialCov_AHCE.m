function [C] = SpatialCov_AHCE(Param, r)
% SpatialCov_AHCE - Computes spatial covariance using the AHCE model.
%
% This function implements the Anisotropic Hyperbolic Covariance Estimator
% (AHCE) for 3D spatial data, which uses a modified Bessel function of the
% second kind. It assumes the dimension d = 3, which implies order n = 1/2.
%
% INPUTS:
%   Param : A 1x4 vector containing the AHCE model parameters:
%           [V, xi, a, nugget]
%               V      = Variance scaling factor (adjusted internally)
%               xi     = Scale (range-like) parameter
%               a      = Shape parameter for the Bessel function
%               nugget = Nugget effect (discontinuity at very small distances)
%
%   r     : Distance matrix or array of pairwise distances
%
% OUTPUT:
%   C     : Covariance values corresponding to each distance in r
%
% NOTE:
%   - Distances are normalized to the range [0, 100] for numerical stability.
%   - Very small distances (r ≈ 0) are clamped to avoid singularity in BesselK.

% ---------------- START OF COMPUTATION ----------------

% Set order of Bessel function based on dimensionality (d = 3 → n = 1/2)
n = 1/2;

% Normalize distance values to [0, 100]
minr = min(min(r));
maxr = max(max(r));
K = 100 / (maxr - minr);   % Scaling factor
r2 = r / K;                % Apply scaling to input distances

% Truncate very small distances to avoid singularity in besselk(n, 0)
r2(r2 < 1e-5) = 1e-5;

% Extract and normalize parameters
V    = Param(1) * (1 / K)^(1 - n);  % Adjust variance scaling
xi   = Param(2) / K;                % Normalize scale parameter
a    = Param(3);                    % Shape parameter stays the same
nug  = Param(4);                    % Nugget effect

% Compute the covariance
A = V * xi^(n - 1);                 % Numerator scaling
B = sqrt(2 * pi) * n * a^n * 1;     % Constant denominator term (1 = r^0)
C = A ./ B * besselk(n, a * r2 / xi);% Covariance using Bessel function

% Add nugget effect where distances are nearly zero
C = C + (nug * (r2 <= 1e-5));

end


