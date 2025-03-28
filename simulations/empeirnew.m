function [Variogram, distance, Pairsperclass] = empeirnew(Lags, X2, Y2, Diak, flag, MDIS, DIS, Rs);
%   Empirical Cross-Variogram Estimator for 2D Non-Euclidean Data
%
%   Computes the empirical cross-variogram between two variables using robust
%   estimators. Supports Euclidean and spherical distance metrics.
%
%   INPUTS:
%       Lags       : Number of lag classes
%       X2, Y2     : Coordinates of points (vectors)
%       Diak       : Matrix of fluctuation values [Z1 Z2]
%       flag       : 1 to plot the result, 0 to skip
%       MDIS       : Fraction of maximum pairwise distance to use (default = 0.425)
%       DIS        : Minkowski power (e.g., 2 = Euclidean, 1 = Manhattan, 0 = Spherical)
%       Rs         : Radius of sphere if DIS == 0 (optional)
%
%   OUTPUTS:
%       Variogram      : Robust cross-variogram values for each lag class
%       distance        : Center distance of each lag class
%       Pairsperclass   : Number of point pairs contributing to each class
%
%   NOTES:
%       - Uses robust variogram estimator (Dowd, 1984)
%       - Ignores lag classes with fewer than 30 pairs
%       - Angle is fixed to isotropic (f = π/2, tole = π/2)
%

    f = pi/2;
    tole = pi/2;

    if nargin < 6
        MDIS = 0.425
        DIS = 2;
    end
    if MDIS > 1
        MDIS = 1;
    end

    % Fixed isotropic parameters
    f2 = f * 360/2/pi;
    f3 = (f - pi/2) * 360/2/pi;
    tole2 = tole * 360/2/pi;

    t0 = cputime;    % Start timing

    % Combine input data into one matrix
    n = length(Diak);
    maxtim = max(Diak);

    X = [zeros(length(Diak),1) X2 Y2 Diak];

    [n m] = size(X);
    nx = X(:,2);
    ny = X(:,3);
    value = X(:,4);
    value2 = X(:,5);

    % Define angular bounds for direction filtering
    minf = f - tole;
    maxf = f + tole;

     %======================================================================
    %   COMPUTE PAIRWISE DISTANCES BETWEEN ALL POINTS
    %======================================================================
    if DIS > 0
      % Euclidean or Minkowski distance
      AP = pdist2([X2 Y2],[X2 Y2],'minkowski',DIS);
    else
      % Spherical manifold distance
      M = spherefactory(2);
      DS(n,n) = 0;
      for gr = 1:n
        for st = gr:n
          x1 = [X2(gr); Y2(gr)]/Rs; x2=[X2(st); Y2(st)]/Rs;
          DS(gr,st) = M.dist(x1,x2);
        end
      end
      AP =(DS + DS' - diag(diag(DS))) * Rs;
    end

    %======================================================================
    %   DEFINE LAG BINS
    %======================================================================
    rcl = zeros((Lags+1),1);
    MAP = MDIS * max(max(AP));
    lagd = MAP/Lags/2;

    % Build lag centers
    rcl(1) = 0;
    for i = 2:Lags+1
        rcl(i) = rcl(i-1)+2 * lagd;
    end

    %======================================================================
    %   INITIALIZE ACCUMULATORS
    %======================================================================
    class = zeros(n,n);
    t = zeros(n,n);
    prwtovar = zeros(2*(Lags+1),1);
    pointsinclass = zeros(Lags+1,1);
    BG(n,n) = NaN;
    % Loop through all point pairs
    for i = 1:n
      for j = 1:n
        class(i,j) = round(AP(i,j)/(2*lagd))+1;
        if class(i,j) < Lags + 2
          dx = nx(j) - nx(i);
          dy = ny(j) - ny(i) + 0.000001;
          t(i,j) = acot(dx/dy + 0.000001);   % Compute angle
          % Check if within direction tolerance (two semicircles)
          if minf < t(i,j)
            if t(i,j) < maxf
              if AP(i,j) > eps
                pointsinclass(class(i,j)) = pointsinclass(class(i,j)) + 1;
                prwtovar(class(i,j)) = prwtovar(class(i,j)) + (abs(value(i) - value(j)))^0.5 * (abs(value2(i) - value2(j)))^0.5;
              end
            end
          end
          if minf-pi < t(i,j)
            if t(i,j) < maxf-pi
              if AP(i,j) > eps
                pointsinclass(class(i,j)) = pointsinclass(class(i,j)) + 1;
                prwtovar(class(i,j)) = prwtovar(class(i,j)) + (abs(value(i) - value(j)))^0.5 * (abs(value2(i) - value2(j)))^0.5;
              end
            end
          end
        end
      end
    end

    %======================================================================
    %   COMPUTE VARIOGRAM USING ROBUST ESTIMATOR
    %======================================================================
    var = zeros(Lags+1,1);
    secvar = zeros(Lags+1,1);

    for i = 1:(Lags+1)
      secvar(i) = (prwtovar(i)/pointsinclass(i))^2;
      var(i) = secvar(i)/(0.494/pointsinclass(i)+0.457)/2;
      if pointsinclass(i) < 30
          var(i) = NaN;
      end
    end

    % Compute lag distances for plotting
    distance = zeros(Lags+1,1);
    for i = 2:Lags+1
        distance(i) = (i-1)*2*lagd;
    end
    DDD(1:Lags+1) = 0;
    for i = 1:2:2*Lags + 2
        distance2(i/2+0.5) = i * lagd;
    end

    % Output variables
    Variogram = var;
    Variogram(1) = nan;
    Pairsperclass = pointsinclass;

    %======================================================================
    %   PLOTTING
    %======================================================================
    if nargin > 6 && flag == 1
      fig = figure;
      axes1 = axes('Parent',fig, 'fontsize',16);
      hold(axes1,'all');
      plot(distance,Variogram,'ro','MarkerFaceColor','r','MarkerSize',5);
      hold on;
      plot(0,0,'k.');
      xlabel('distance');
      ylabel('\gamma(r)');
      title('Empirical Semivariogram');
      hold off;
    end

    %======================================================================
    %   CONVERT MODEL PARAMETERS BACK TO INTERPRETABLE FORMAT
    %======================================================================
    G = isnan(Variogram);
    Variogram(G==1) = [];
    distance(G==1) = [];
    Pairsperclass(G==1) = [];

    Tol = cputime-t0;  % Total execution time (optional output if needed)
end
