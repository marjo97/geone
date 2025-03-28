function [Cu] = CovMat_Cu(LOC, LOCp, MODEL, Param, DIS, Rs)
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
%                   5 = HCE
%       Param   : Model parameters:
%       DIS     : Distance metric:
%                   1 = Manhattan
%                   2 = Euclidean (default)
%                   0 = Spherical manifold (requires Rs)
%       Rs      : Sphere radius (only required if DIS == 0)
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

    %======================================================================
    %  COMPUTE DISTANCE MATRIX
    %======================================================================
    if DIS > 0
      % Minkowski (Euclidean, Manhattan, etc.)
      DMAT = pdist2(LOC, LOCp, 'minkowski', DIS);
    else
      n = length(LOC);
      X = LOC(:,1); Y = LOC(:,2);
      M = spherefactory(2);
      DMAT(n,1) = 0;
      for gr = 1:n
        x1 = [X(gr); Y(gr)] / Rs;
        x2 = LOCp' / Rs;
        DMAT(gr, 1)= M.dist(x1, x2); % Euclidean distance
      end

      DMAT = DMAT * Rs;
    end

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
    end

    % Assign Cu (No nugget effect for covariance)
    Cu = Cx;

end

