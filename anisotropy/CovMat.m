function [ Cx ] = CovMat( X, Y, MODEL, Param, DIS, Rs )
%   Computes the covariance matrix for 2D spatial data using various models.
%
%   This function estimates the spatial covariance matrix between all pairs
%   of input locations using a specified variogram model. It supports both
%   Euclidean and spherical (geodesic) distances, and includes several
%   standard and advanced covariance models.
%
%   INPUTS:
%       X, Y    : [N x 1] vectors of spatial coordinates.
%       MODEL   : Covariance model selector:
%                   1 = Exponential
%                   2 = Gaussian
%                   3 = Spherical
%                   5 = Model 46a (HCE model using spatial_cov)
%       Param   : Model parameters
%       DIS     : Distance metric
%                   1 = Manhattan
%                   2 = Euclidean
%                   0 = Spherical manifold (requires Rs)
%       Rs      : Sphere radius (required only if DIS == 0)
%
%   OUTPUT:
%       Cx      : [N x N] Covariance matrix for input locations
%

    LOC = [X Y];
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
      % Minkowski distance (e.g., Euclidean if DIS=2)
      DMAT = pdist2(LOC, LOC, 'minkowski', DIS);
    else
      % Spherical manifold distance
      n = length(X);
      M = spherefactory(2);
      DMAT(n,n) = 0;
      for gr = 1:n
        for st = gr:n
          x1 = [X(gr); Y(gr)] / Rs; x2=[X(st); Y(st)] / Rs;
          DMAT(gr,st) = M.dist(x1,x2);
        end
      end
      % Symmetrize and scale back
      DMAT=(DMAT + DMAT' - diag(diag(DMAT))) * Rs;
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

    n = length(X);
    % Add Nugget Effect to Diagonal
    Cx = Cx + eye(n) * Param(3);

end

