function [EKT, Xk, Yk, SF, PLG] = SOK(XT, XTp, B, Param1, Param2, ParamCV, MDIS, DIS, MODEL, minneigh)
%   Ordinary Co-Kriging (Simple version) for two variables (Z1 and Z2).
%
%   Performs spatial prediction (co-kriging) at grid locations using
%   cross-covariances and covariances between two variables.
%
%   INPUTS:
%       XT        : [N x 4] data matrix with columns [X Y Z1 Z2]
%       XTp       : [M x 2] grid of prediction locations [Xp Yp]
%       B         : 2x2 coregionalization matrix, B = [b11 b12; b21 b22]
%       Param1    : [s², range, nugget] for Z1
%       Param2    : [s², range, nugget] for Z2
%       ParamCV   : [s², range, nugget] for cross-covariance Z1-Z2
%       MDIS      : Relative maximum distance as a fraction of min range
%       DIS       : Distance metric (e.g., 2 = Euclidean)
%       MODEL     : Covariance model selector:
%                   1 = Exponential
%                   2 = Gaussian
%                   3 = Spherical
%                   5 = Model 46a (sill + range form)
%       minneigh  : Minimum required neighbors for estimation (default = 3)
%
%   OUTPUTS:
%       EKT       : [ny x nx x 2] Co-kriging predictions for Z1 and Z2
%       Xk, Yk    : Unique x and y grid locations
%       SF        : [ny x nx x 2] Kriging standard deviation (currently NaN)
%       PLG       : Number of neighbors used for each grid cell
%

    %======================================================================
    %   INITIALIZATION AND DEFAULTS
    %======================================================================
    if nargin < 10
       minneigh = 3;
    end
    if minneigh < 1
        minneigh = 1;
    end

    Xp = XTp(:,1);
    Yp = XTp(:,2);

    LOC = [XT(:,1) XT(:,2)];
    n = length(XT);
    Xk = unique(Xp); nx = length(Xk);
    Yk = unique(Yp); ny = length(Yk);

    EKT = nan(ny,nx,2);   % Predictions (Z1, Z2)
    SF = nan(ny,nx,2);    % Kriging variance (not used currently)
    PLG(ny,nx,1) = 0;     % Neighbor count

    % Define min/max neighborhood distance
    mindis = 100 * eps;
    maxdis = MDIS * min([Param1(2); Param2(2); ParamCV(2)]);
    % Extract B matrix components
    B11 = B(1, 1); B12 = B(1, 2);
    B21 = B(2, 1); B22 = B(2, 2);

    %======================================================================
    %   FULL COVARIANCE MATRICES
    %======================================================================
    Ccv = CovMat(XT(:,1), XT(:,2), MODEL, ParamCV, DIS);  % cross-cov
    C1  = CovMat(XT(:,1), XT(:,2), MODEL, Param1, DIS);   % Z1 auto-cov
    C2  = CovMat(XT(:,1), XT(:,2), MODEL, Param2, DIS);   % Z2 auto-cov

    % Combined covariance matrix (block form)
    Cx = [B11*C1 B12*Ccv; B21*Ccv B22*C2];

    %======================================================================
    %   LOOP OVER ALL GRIDS
    %======================================================================
    for LOOPi = 1:ny      % Northing
        for LOOPj = 1:nx  % Easting
          % Current prediction point
          xshm = Xk(LOOPj);
          yshm = Yk(LOOPi);
          LOCp = [xshm yshm];

          % Compute distances to known points
          AP = pdist2(XT(:,1:2), [xshm yshm], 'minkowski', DIS);
          clear x y v1 v2
          x = NaN; y = NaN; v1 = NaN; v2 = NaN;

          DD = AP > mindis & AP < maxdis; % Neighborhood mask

          % Count neighbors
          PLG(LOOPi,LOOPj,1) = sum(DD);
          % Extract neighboring points and values
          x = XT(DD,1);
          y = XT(DD,2);
          v1 = XT(DD,3);
          v2 = XT(DD,4);

          % If enough neighbors are available
          if PLG(LOOPi,LOOPj,1) >= minneigh
            clear Cu1 Cu2 Cucv
            % Compute covariances between neighbors and prediction point
            Cu1(1:PLG(LOOPi,LOOPj,1), 1)  = CovMat_Cu( [x y], LOCp, MODEL, Param1, DIS );
            Cu2(1:PLG(LOOPi,LOOPj,1), 1)  = CovMat_Cu( [x y], LOCp, MODEL, Param2, DIS );
            Cucv(1:PLG(LOOPi,LOOPj,1), 1) = CovMat_Cu( [x y], LOCp, MODEL, ParamCV, DIS );

            % Construct right-hand side vector
            Cu = [B11*Cu1 B12*Cucv; B21*Cucv B22*Cu2;eye(2)];

            % Construct kriging system (Cxx)
            A = B11 * C1(DD,DD);
            B = B12 * Ccv(DD,DD);
            C = B21 * Ccv(DD,DD);
            D = B22 * C2(DD,DD);
            o = max(size(A));
            E = eye(2);
            F = repmat(E,o,1);
            % Fill in Cxx
            Cxx = zeros(0+2,0+2);
            Cxx(1:o,1:o) = A;
            Cxx(1:o,o+1:o*2) = B;
            Cxx(1:2*o,o*2+1:o*2+2) = F;
            Cxx(o+1:2*o,1:o) = C;
            Cxx(o+1:2*o,o+1:o*2) = D;
            Cxx(o*2+1:o*2+2,1:o*2) = F';

            % Solve kriging system
            L = Cxx\Cu;

            % Compute co-kriging estimates
            EkTEM = [v1',v2'] * L(1:PLG(LOOPi,LOOPj,1)*2,:);
            SfTEM = (sqrt( L(1:PLG(LOOPi,LOOPj,1)*2,:)'*Cu(1:PLG(LOOPi,LOOPj,1)*2,:) +L(end-1:end,:) ));
            EKT(LOOPi,LOOPj,1) = EkTEM(1);  % Z1
            EKT(LOOPi,LOOPj,2) = EkTEM(2);  % Z2

            SF(LOOPi,LOOPj,1) = NaN;
            SF(LOOPi,LOOPj,2) = NaN;
          end
        end
    end
end

