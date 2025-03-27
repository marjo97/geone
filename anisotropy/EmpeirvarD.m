function [Variogram, distance, Pairsperclass] = EmpeirvarD(Lags, f, tole, X2, Y2, Diak, flag, MDIS, DIS, Rs);
%   Computes the empirical semivariogram for 2D spatial data.
%
%   This function estimates the empirical semivariogram using pairwise
%   comparisons between spatial points, grouped into directional lag bins.
%
%   INPUTS:
%       Lags     : Number of lag classes (bins)
%       f        : Main direction (in radians)
%       tole     : Angular tolerance (in radians)
%       X2, Y2   : Coordinates of spatial points
%       Diak     : Variable of interest (values at the coordinates)
%       flag     : 1 to plot the semivariogram, 0 to suppress plotting
%       MDIS     : Maximum proportion of pair distance used (default 0.425)
%       DIS      : Distance metric (2 = Euclidean, 0 = spherical manifold)
%       Rs       : Sphere radius (required if DIS == 0)
%
%   OUTPUTS:
%       Variogram      : Semivariogram values per lag class
%       distance       : Center distance of each lag class
%       Pairsperclass  : Number of point pairs contributing to each class
%
%   NOTES:
%       - Lag classes with fewer than 25 pairs are ignored (set to NaN)
%       - Uses a robust semivariogram estimator
%       - Assumes angles between (0, pi/2)
%       - Not reliable for very small distances

  if nargin < 8
      MDIS = 0.425;
  end
  if nargin < 10
      Rs = 1;
  end
  if MDIS > 1
      MDIS = 1;
  end

  % Convert radians to degrees for direction and tolerance
  f2 = f * 180 / pi;
  f3 = (f - pi / 2) * 180 / pi;
  tole2 = tole * 180 / pi;

  t0 = cputime; % Start timing

  % Combine input data into one matrix
  X = [zeros(length(Diak),1) X2 Y2 Diak];
  [n m] = size(X);
  nx = X(:, 2);
  ny = X(:, 3);
  value = X(:, 4);

  % Define angular bounds for direction filtering
  minf = f - tole;
  maxf = f + tole;

  %======================================================================
  %   COMPUTE PAIRWISE DISTANCES BETWEEN ALL POINTS
  %======================================================================
  if DIS > 0
      % Euclidean or Minkowski distance
      AP = pdist2([X2 Y2], [X2 Y2], 'minkowski', DIS);
  else
      % Spherical manifold distance
      M = spherefactory(2);  % Manifold for 2D sphere
      DS(n, n) = 0;
      for gr = 1:n
          for st = gr:n
              x1 = [X2(gr); Y2(gr)] / Rs;
              x2 = [X2(st); Y2(st)] / Rs;
              DS(gr, st) = M.dist(x1, x2);
          end
      end
      AP = (DS + DS' - diag(diag(DS))) * Rs;  % Symmetrize
  end

  %======================================================================
  %   DEFINE LAG BINS
  %======================================================================
  rcl = zeros((Lags + 1), 1);    % Lag class centers
  MAP = MDIS * max(max(AP));     % Max pair distance to consider
  lagd = MAP / Lags / 2;         % Radius of each bin

  % Build lag centers
  rcl(1) = 0;
  for i = 2:Lags + 1
      rcl(i) = rcl(i - 1) + 2 * lagd;
  end

  %======================================================================
  %   INITIALIZE ACCUMULATORS
  %======================================================================
  class = zeros(n, n);                   % Lag class indices
  t = zeros(n, n);                       % Angle between points
  prwtovar = zeros(2 * (Lags + 1), 1);   % For robust estimator
  pointsinclass = zeros(Lags + 1, 1);    % Pair count per bin

  % Loop through all point pairs
  for i = 1:n
      for j = 1:n
          class(i, j) = round(AP(i, j) / (2 * lagd)) + 1;
          if class(i, j) < Lags + 2
              dx = nx(j) - nx(i);
              dy = ny(j) - ny(i) + 1e-6;
              t(i, j) = acot(dx / dy + 1e-6);  % Compute angle

              % Check if within direction tolerance (two semicircles)
              if ((minf < t(i, j) && t(i, j) < maxf) || ...
                  (minf - pi < t(i, j) && t(i, j) < maxf - pi))

                  if AP(i, j) > eps
                      pointsinclass(class(i, j)) = pointsinclass(class(i, j)) + 1;
                      prwtovar(class(i, j)) = prwtovar(class(i, j)) + ...
                          (abs(value(i) - value(j)))^0.5;
                  end
              end
          end
      end
  end

  %======================================================================
  %   COMPUTE VARIOGRAM USING ROBUST ESTIMATOR
  %======================================================================
  var = zeros(Lags + 1, 1);
  secvar = zeros(Lags + 1, 1);

  for i = 1:(Lags + 1)
      if pointsinclass(i) >= 25
          secvar(i) = (prwtovar(i) / pointsinclass(i))^4;
          var(i) = secvar(i) / (0.494 / pointsinclass(i) + 0.457) / 2;
      else
          var(i) = NaN;
      end
  end

  % Compute lag distances for plotting
  distance = zeros(Lags + 1, 1);
  for i = 2:Lags + 1
      distance(i) = (i - 1) * 2 * lagd;
  end

  % Output variables
  Variogram = var;
  Variogram(1) = NaN; % Discard bin at r = 0
  Pairsperclass = pointsinclass;

  %======================================================================
  %   PLOTTING
  %======================================================================
  if nargin > 6 && flag == 1
      fig = figure;
      axes1 = axes('Parent', fig, 'fontsize', 16);
      hold(axes1, 'on');
      plot(distance, Variogram, 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 5);
      plot(0, 0, 'k.');
      xlabel('Distance');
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

  Tol = cputime - t0; % Total execution time (optional output if needed)
end
