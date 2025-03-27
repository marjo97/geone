function [R,EKT, PLG] = SOK_CVAn(XT, B, Param1, Param2, ParamCV, MDIS, DIS, MODEL)
%   Cross-validation using Ordinary Co-Kriging for two variables with anisotropy.
%
%   This function performs leave-one-out cross-validation (LOOCV) using
%   ordinary co-kriging for two spatial variables (Z1 and Z2), considering
%   anisotropic variogram parameters.
%
%   INPUTS:
%       XT        : [N x 4] matrix of known data points [X Y Z1 Z2]
%       B         : 2x2 coregionalization matrix [b11 b12; b21 b22]
%       Param1    : [s², range_x, range_y, nugget] for Z1
%       Param2    : [s², range_x, range_y, nugget] for Z2
%       ParamCV   : [s², range_x, range_y, nugget] for cross-variogram Z1-Z2
%       MDIS      : Maximum search radius as a fraction of min(range_x)
%       DIS       : Distance metric (e.g., 2 = Euclidean)
%       MODEL     : Variogram model type (currently only HCE supported)
%
%   OUTPUTS:
%       R         : [r1, r2, RMSE1, RMSE2], where:
%                       r1, r2 = Pearson correlation for Z1 and Z2
%                       RMSE1, RMSE2 = Root mean squared error for Z1 and Z2
%       EKT       : [N x 2] matrix of predicted values at data points
%       PLG       : [N x 1] number of neighbors used for each prediction
%
    %======================================================================
    %   INITIALIZATION
    %======================================================================
    LOC = [XT(:,1) XT(:,2)];  % Spatial coordinates
    n = length(XT);           % Number of data points

    EKT = nan(n,2);           % Store co-kriging predictions
    PLG(n,1) = 0;             % Number of neighbors for each point

    % Distance thresholds
    mindis = 100 * eps;
    maxdis = MDIS * min([Param1(2); Param2(2); ParamCV(2)]); % Percentage of the major axis

    % Extract coregionalization coefficients
    B11 = B(1,1); B12 = B(1,2);
    B21 = B(2,1); B22 = B(2,2);

    Ranis1 = Param1(3) / Param1(2); % Anisotropic ratio, y / x
    Ranis2 = Param2(3) / Param2(2);
    RanisCV = ParamCV(3) / ParamCV(2);

    %======================================================================
    %   COMPUTE FULL COVARIANCE MATRICES
    %======================================================================
    if DIS > 0
      % Anisotropic covariances
      Ccv = CovMatAn(XT(:,1), XT(:,2), MODEL, ParamCV, DIS);
      C1 = CovMatAn(XT(:,1), XT(:,2), MODEL, Param1, DIS);
      C2 = CovMatAn(XT(:,1), XT(:,2), MODEL, Param2, DIS);
    else
        error('Spherical manifold distances not supported for anisotropic models.');
    end

    % Full covariance matrix (used in kriging system)
    Cx = [B11*C1 B12*Ccv; B21*Ccv B22*C2];

    %======================================================================
    %   CROSS-VALIDATION LOOP: LEAVE-ONE-OUT KRIGING
    %======================================================================
    for LOOP = 1:n
      % Leave-one-out prediction location
      xshm = XT(LOOP,1);
      yshm = XT(LOOP,2);
      LOCp = [xshm yshm];

      % Compute distances to all other points
      if DIS > 0
        AP = pdist2(XT(:,1:2), [xshm yshm], 'minkowski', DIS);
      else
        error('Spherical manifold distances not supported for anisotropic models.');
      end

      PLG(LOOP,1)=0;
      clear x y v1 v2
      x = NaN; y = NaN; v1 = NaN; v2 = NaN;

      % Select neighbors (excluding the point itself)
      DD = AP > mindis & AP < maxdis;
      PLG(LOOP,1) = sum(DD);
      x=XT(DD,1);
      y=XT(DD,2);
      v1=XT(DD,3);
      v2=XT(DD,4);

      if PLG(LOOP,1) > 0
        clear Cu1 Cu2 Cucv
        % Extract neighbor coordinates and values
        x = XT(DD, 1);
        y = XT(DD, 2);
        v1 = XT(DD, 3);
        v2 = XT(DD, 4);
        if DIS > 0
          % Compute covariances between neighbors and prediction location
          Cu1(1:PLG(LOOP,1), 1) = CovMat_CuAn([x y], LOCp, MODEL, Param1, DIS);
          Cu2(1:PLG(LOOP,1), 1) = CovMat_CuAn([x y], LOCp, MODEL, Param2, DIS);
          Cucv(1:PLG(LOOP,1), 1) = CovMat_CuAn([x y], LOCp, MODEL, ParamCV, DIS);
        else
            error('Spherical manifold distances not supported for anisotropic models.');
        end

        % Right-hand side (covariances with prediction location + constraints)
        Cu = [B11*Cu1 B12*Cucv; B21*Cucv B22*Cu2; eye(2)];  % Lagrange multiplier rows
        A = B11 * C1(DD,DD);
        B = B12 * Ccv(DD,DD);
        C = B21 * Ccv(DD,DD);
        D = B22 * C2(DD,DD);
        % Build kriging system matrix (Cxx)
        o = max(size(A));
        E = eye(2);
        F = repmat(E,o,1);
        Cxx = zeros(0+2,0+2);
        % Fill blocks of the kriging matrix
        Cxx(1:o,1:o) = A;
        Cxx(1:o,o+1:o*2) = B;
        Cxx(1:2*o,o*2+1:o*2+2) = F;
        Cxx(o+1:2*o,1:o) = C;
        Cxx(o+1:2*o,o+1:o*2) = D;
        Cxx(o*2+1:o*2+2,1:o*2) = F';

        % Solve the system
        L=Cxx\Cu;

        % Compute predicted values using the weights
        EKT(LOOP,1:2) = [v1',v2'] * L(1:PLG(LOOP,1) * 2,:);
      end
    end

    %======================================================================
    %   ERROR METRICS: RMSE AND PEARSON CORRELATIONS
    %======================================================================
    ERR = (XT(:,3:4) - EKT);    % Prediction error
    RMSE = sqrt(mean(ERR(~isnan(ERR)).^2));

    % Logical indexing for valid predictions
    I = 1 - isnan(EKT(:,2))>0;

    % Compute correlation coefficients
    r1 = corr(XT(I,3), EKT(I,1));
    r2 = corr(XT(I,4), EKT(I,2));

    % Final output: correlation and RMSE for both variables
    R = [r1 r2 RMSE];

end

