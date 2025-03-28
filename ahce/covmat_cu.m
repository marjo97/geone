function [Cu] = covmat_cu(LOC, LOCp, MODEL, Param, DIS)
%   Computes the covariance vector between data locations and a prediction point.
%
%   This function calculates the covariance between a set of known locations
%   and a single estimation point using a specified variogram model. It
%   supports multiple covariance models and both Euclidean and spherical
%   distance metrics.
%
%   INPUTS:
%       LOC     : [N x 2] coordinates of known data points [X, Y]
%       LOCp    : [1 x 2] coordinates of prediction point [Xp, Yp]
%       MODEL   : Covariance model selector:
%                   1 = Exponential
%                   2 = Gaussian
%                   3 = Spherical
%                   5 = New Model 46a (HCE model, sill & range)
%                   6 = AHCE (parameters are [V, xi, a, nugg])
%       Param   : Model parameters:
%       DIS     : Distance metric:
%                   1 = Manhattan
%                   2 = Euclidean (default)
%                   0 = Spherical manifold (requires Rs)
%
%   OUTPUT:
%       Cu      : [N x 1] covariance vector between LOC and LOCp
%
%   NOTE:
%       - Nugget effect is not included in Cu (added elsewhere if needed).
%       - SpatialCov_a and SpatialCov_b are assumed available for models 4 and 5.
%
    %======================================================================
    %  DEFINE STANDARD COVARIANCE MODEL FUNCTIONS (EXP, GAUSSIAN, SPHERICAL)
    %======================================================================
    gexp = @(expo, r) expo(1) * (exp(-3 * (r / expo(2))));
    ggau = @(gau, r) gau(1) * (exp(-3 * (r / gau(2)).^2));
    gsph = @(sph, r) sph(1) * (1 - 1.5 * r / sph(2) + 0.5 * (r / sph(2)).^3) .* (r < sph(2));

    % Minkowski distance (e.g., Euclidean if DIS=2)
    DMAT = pdist2(LOC, LOC, 'minkowski', DIS);

    % Select Model for Covariance Calculation
    if MODEL == 1      % Exponential
        Cx = gexp(Param, DMAT);
    elseif MODEL == 2  % Gaussian
        Cx = ggau(Param, DMAT);
    elseif MODEL == 3  % Spherical
        Cx = gsph(Param, DMAT);
    elseif MODEL == 5  % Model 46a (HCE / spatial_cov)
        b = Param(2) / 2.506;
        V = 6.281 * b^2 * Param(1);
        Cx = spatial_cov([V, b, 0], DMAT); % Assume nugget = 0
    elseif MODEL == 6  % AHCE
        % [ V, xi, a, nugget] <== V= eta_o * b * t
        Cx = SpatialCov_AHCE(Param, DMAT);
    end

    % Assign Cu (No nugget effect for covariance)
    Cu = Cx;

end


