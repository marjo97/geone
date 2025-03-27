function [R,EKT, PLG] = SOK_CV(XT, B, Param1, Param2, ParamCV, MDIS, DIS, MODEL, Rs)
%   Cross-validation with Ordinary Co-Kriging for two variables (Z1, Z2).
%
%   Performs leave-one-out cross-validation using ordinary co-kriging
%   with given variogram models, including covariance and cross-covariance
%   structures, supporting Euclidean or spherical manifold distances.
%
%   INPUTS:
%       XT        : [N x 4] matrix with columns [X, Y, Z1, Z2]
%       B         : 2x2 coregionalization matrix [b11 b12; b21 b22]
%       Param1    : [s², range, nugget] parameters for Z1
%       Param2    : [s², range, nugget] parameters for Z2
%       ParamCV   : [s², range, nugget] parameters for cross-variogram Z1-Z2
%       MDIS      : Neighborhood radius as % of smallest range (e.g., 0.425)
%       DIS       : Distance metric; 2 = Euclidean, 0 = Spherical manifold
%       MODEL     : Covariance model type:
%                     1 = Exponential
%                     2 = Gaussian
%                     3 = Spherical
%                     5 = Model 46a (Sill + Range)
%       Rs        : Radius of the sphere (only if DIS == 0)
%
%   OUTPUTS:
%       R         : [r1, r2, RMSE1, RMSE2]
%                     - r1, r2: Pearson correlation for Z1 and Z2
%                     - RMSE1, RMSE2: Root mean square error for Z1 and Z2
%       EKT       : [N x 2] matrix of predicted values for Z1 and Z2
%       PLG       : [N x 1] number of neighbors used per prediction
%
    %======================================================================
    %   INITIALIZATION
    %======================================================================
    LOC = [XT(:,1) XT(:,2)];  % Spatial coordinates
    n = length(XT);           % Number of data points

    EKT = nan(n,2);           % Output predictions
    PLG(n,1) = 0;             % Neighbor count per point

    % Define search radius based on the smallest variogram range
    mindis = 100 * eps;
    maxdis = MDIS * min([Param1(2); Param2(2); ParamCV(2)]);

    % Extract coregionalization coefficients
    B11 = B(1,1); B12 = B(1,2); B21 = B(2,1); B22 = B(2,2);

    %======================================================================
    %   COMPUTE FULL COVARIANCE MATRICES
    %======================================================================
    if DIS > 0
      % Euclidean space
      Ccv = CovMat(XT(:,1), XT(:,2), MODEL, ParamCV, DIS);
      C1 = CovMat(XT(:,1), XT(:,2), MODEL, Param1, DIS);
      C2 = CovMat(XT(:,1), XT(:,2), MODEL, Param2, DIS);
    else
      % Spherical manifold
      Ccv = CovMat(XT(:,1), XT(:,2), MODEL, ParamCV, DIS, Rs);
      C1 = CovMat(XT(:,1), XT(:,2), MODEL, Param1, DIS, Rs);
      C2 = CovMat(XT(:,1), XT(:,2), MODEL, Param2, DIS, Rs);
    end

    % Build block covariance matrix (full model)
    Cx = [B11*C1 B12*Ccv; B21*Ccv B22*C2];

    %======================================================================
    %   CROSS-VALIDATION LOOP: LEAVE-ONE-OUT KRIGING
    %======================================================================
    for LOOP = 1:n
      % Leave-one-out prediction location
      xshm = XT(LOOP,1);
      yshm = XT(LOOP,2);
      LOCp =[xshm yshm];

      % Compute distances to all other points
      if DIS > 0
        AP = pdist2(XT(:,1:2), [xshm yshm], 'minkowski', DIS);
      else
        % Spherical manifold distance calculation
        X = XT(:,1); Y = XT(:,2);
        M = spherefactory(2);
        DS(n,1) = 0;
        for gr = 1:n
          x1 = [X(gr); Y(gr)] / Rs; x2 = [xshm yshm] / Rs;
          DS(gr,1) = M.dist(x1,x2);
        end
        AP = DS * Rs;
      end

      PLG(LOOP,1)=0;
      clear x y v1 v2
      x = NaN; y = NaN; v1 = NaN; v2 = NaN;

      % Select neighbors within defined distance
      DD = AP > mindis & AP < maxdis;
      PLG(LOOP,1) = sum(DD);

      if PLG(LOOP,1) > 0
        clear Cu1 Cu2 Cucv
        % Extract neighbor coordinates and values
        x = XT(DD, 1);
        y = XT(DD, 2);
        v1 = XT(DD, 3);
        v2 = XT(DD, 4);
        % Compute covariances between neighbors and target point
        if DIS>0
          Cu1(1:PLG(LOOP,1), 1) = CovMat_Cu([x y], LOCp, MODEL, Param1, DIS);
          Cu2(1:PLG(LOOP,1), 1) = CovMat_Cu([x y], LOCp, MODEL, Param2, DIS);
          Cucv(1:PLG(LOOP,1), 1) = CovMat_Cu([x y], LOCp, MODEL, ParamCV, DIS);
        else
          Cu1(1:PLG(LOOP,1), 1) = CovMat_Cu([x y], LOCp, MODEL, Param1, DIS, Rs);
          Cu2(1:PLG(LOOP,1), 1) = CovMat_Cu([x y], LOCp, MODEL, Param2, DIS, Rs);
          Cucv(1:PLG(LOOP,1), 1) = CovMat_Cu([x y], LOCp, MODEL, ParamCV, DIS, Rs);
        end

        % Assemble right-hand side vector with constraints
        Cu = [B11*Cu1 B12*Cucv; B21*Cucv B22*Cu2; eye(2)];
        A = B11 * C1(DD,DD);
        B = B12 * Ccv(DD,DD);
        C = B21 * Ccv(DD,DD);
        D = B22 * C2(DD,DD);
        % Construct kriging system matrix (Cxx)
        o = max(size(A));
        E = eye(2);
        F = repmat(E,o,1);
        % Fill blocks of Cxx
        Cxx = zeros(0+2,0+2);
        Cxx(1:o,1:o) = A;
        Cxx(1:o,o+1:o*2) = B;
        Cxx(1:2*o,o*2+1:o*2+2) = F;
        Cxx(o+1:2*o,1:o) = C;
        Cxx(o+1:2*o,o+1:o*2) = D;
        Cxx(o*2+1:o*2+2,1:o*2) = F';

        % Solve kriging system
        L = Cxx\Cu;

        % Predict values at location using kriging weights
        EKT(LOOP,1:2) = [v1',v2'] * L(1:PLG(LOOP,1)*2,:);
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

