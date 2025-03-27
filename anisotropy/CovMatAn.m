function [Cx] = CovMatAn(X, Y, MODEL, Param, DIS)
%   Computes the anisotropic covariance matrix for 2D spatial data.
%
%   This function calculates the covariance matrix for a spatial field with
%   directional anisotropy using a Minkowski-based distance metric. It is
%   specifically tailored for models like Hristopulos' HCE (H6) where range
%   anisotropy is present.
%
%   INPUTS:
%       X, Y    : [N x 1] vectors of spatial coordinates.
%       MODEL   : Covariance model selector (currently unused; only HCE supported).
%       Param   : [sill, range_x, range_y, nugget]
%                 - sill    : Overall variance contribution
%                 - range_x : Correlation range in X-direction
%                 - range_y : Correlation range in Y-direction
%                 - nugget  : Nugget effect (micro-scale variance)
%       DIS     : Distance metric power for Minkowski distance
%                 - DIS = 2 for Euclidean (default)
%                 - DIS = 1 for Manhattan, etc.
%
%   OUTPUT:
%       Cx      : [N x N] Anisotropic covariance matrix
%
%   NOTES:
%       - Spherical manifold support (DIS == 0) is NOT implemented here.
%       - Nugget is added only to the diagonal of the matrix.
%       - Uses spatial_cov() to evaluate HCE covariance.
%
%   EXAMPLE:
%       C = CovMatAn(X, Y, 1, [1.5, 10, 5, 0.1], 2);
%
    %======================================================================
    %  VALIDATE INPUTS
    %======================================================================
    if nargin < 5
      error('Not enough input arguments. Expected X, Y, MODEL, Param, and DIS.');
    end

    if length(Param) < 4
      error('Param must have at least four elements: [Sill, Range_x, Range_y, Nugget].');
    end

    %======================================================================
    %  COMPUTE ANISOTROPIC DISTANCES
    %======================================================================
    if DIS > 0
        XD = pdist2(X, X) / Param(2); % Normalize X distances by Range_x
        YD = pdist2(Y, Y) / Param(3); % Normalize Y distances by Range_y
        DMAT = (XD.^DIS + YD.^DIS).^(1/DIS); % Compute Minkowski distance
    else
        error('Manifold processing is not implemented for anisotropic covariance.');
    end

    %======================================================================
    %  COMPUTE COVARIANCE MATRIX
    %======================================================================
    b = 1 / 2.506;  % Fixed scaling factor for range
    V = 6.281 * b^2 * Param(1);  % Compute sill-based covariance
    % Compute core spatial covariance matrix
    Cx = spatial_cov([V, b, 0], DMAT); % Nugget is set to 0

    %======================================================================
    %  ADD NUGGET EFFECT
    %======================================================================
    n = length(X);
    Cx = Cx + eye(n) * Param(4); % Add nugget effect to diagonal

end

