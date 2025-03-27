function [Cu] = CovMat_CuAn(LOC, LOCp, MODEL, Param, DIS)
%   Computes anisotropic covariance between points and a prediction location.
%
%   This function calculates the covariance vector between a set of spatial
%   data points and a single prediction point using an anisotropic variogram
%   model (e.g., Hristopulos' HCE model). It handles directional anisotropy
%   by scaling the x and y distances separately.
%
%   INPUTS:
%       LOC    : [N x 2] matrix of spatial coordinates [X, Y]
%       LOCp   : [1 x 2] coordinates of the prediction location [Xp, Yp]
%       MODEL  : Placeholder for covariance model (only HCE supported)
%       Param  : [sill, range_x, range_y, nugget]
%                  - sill     : Variance contribution
%                  - range_x  : Range along X-axis
%                  - range_y  : Range along Y-axis
%                  - nugget   : Not used here; set to zero
%       DIS    : Minkowski distance metric (e.g., 2 for Euclidean)
%
%   OUTPUT:
%       Cu     : [N x 1] covariance vector between LOC and LOCp
%
%   NOTES:
%       - Only HCE model is supported (MODEL is ignored)
%       - Spherical manifold support (DIS == 0) is NOT implemented
%       - Nugget is excluded by default (can be added externally at r = 0)
%
    %======================================================================
    %  EXTRACT COORDINATES
    %======================================================================
    X = LOC(:,1);
    Xp = LOCp(:,1);
    Y = LOC(:,2);
    Yp = LOCp(:,2);

    %======================================================================
    %  COMPUTE ANISOTROPIC DISTANCES
    %======================================================================
    if DIS > 0
        XD = pdist2(X, Xp) / Param(2); % Normalize X distances by Range_x
        YD = pdist2(Y, Yp) / Param(3); % Normalize Y distances by Range_y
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

    %% ====== Output Covariance Matrix ======
    Cu = Cx; % Covariance matrix without nugget effect

end
