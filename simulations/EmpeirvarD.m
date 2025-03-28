function [Variogram, distance, Pairsperclass]=EmpeirvarD(Lags, X2, Y2, Diak, flag, MDIS, DIS, Rs)
%   Computes empirical semivariogram for 2D spatial data
%
%   This function estimates the empirical semivariogram for a single variable
%   using a robust estimator. It supports both Euclidean and spherical
%   distance metrics.
%
%   INPUT:
%       Lags    : Number of lag classes
%       X2, Y2  : Coordinates of the data points
%       Diak    : Fluctuation values (vector)
%       flag    : If 1, plots the variogram; if 0, skips plotting
%       MDIS    : Maximum cutoff distance as a fraction of the max pair distance
%       DIS     : Distance metric (Minkowski power, 2 = Euclidean)
%                 If DIS == 0, assumes spherical geometry
%       Rs      : Radius of the sphere (used if DIS == 0)
%
%   OUTPUT:
%       Variogram      : Estimated semivariogram values for each lag class
%       distance        : Center distance of each lag class
%       Pairsperclass   : Number of pairs in each class
%
%   NOTE:
%       - Lags with fewer than 25 pairs are ignored
%       - Works reliably for directions within (0, pi/2)
%       - Uses robust Dowd estimator

    lags = Lags;
    f = pi/2; tole = pi/2; % Fixed isotropic semivariogram direction and tolerance

    if nargin < 7
        MDIS = 0.425; % Default max distance ratio
    end
    if MDIS > 1
        MDIS = 1;
    end

    f2 = f * 360 / (2 * pi);
    f3 = (f - pi/2) * 360 / (2 * pi);
    tole2 = tole * 360 / (2 * pi);

    t0 = cputime;

    % Format data for processing
    X = [zeros(length(Diak),1), X2, Y2, Diak];

    [n, m] = size(X);
    nx = X(:,2);
    ny = X(:,3);
    value = X(:,4);

    % Define directional tolerance range
    minf = f - tole;
    maxf = f + tole;

    % Compute pairwise distances
    if DIS > 0
        AP = pdist2([X2 Y2], [X2 Y2], 'minkowski', DIS);
    else
        M = spherefactory(2);
        DS(n, n) = 0;
        for gr = 1:n
            for st = gr:n
                x1 = [X2(gr); Y2(gr)] / Rs;
                x2 = [X2(st); Y2(st)] / Rs;
                DS(gr, st) = M.dist(x1, x2);
            end
        end
        AP = (DS + DS' - diag(diag(DS))) * Rs; % Full symmetric distance matrix
    end

    % Initialize lag bins
    rcl = zeros((Lags + 1), 1);
    MAP = MDIS * max(max(AP)); % Maximum effective cutoff
    lagd = MAP / Lags / 2;      % Lag class width (radius)

    rcl(1) = 0;
    for i = 2:Lags+1
        rcl(i) = rcl(i-1) + 2*lagd;
    end

    % Initialize accumulators
    class = zeros(n, n);
    t = zeros(n, n);
    prwtovar = zeros(2*(Lags+1),1);
    pointsinclass = zeros(Lags+1,1);
    BG(n,n) = NaN;

    % Loop through all pairs and classify them into lags
    for i = 1:n
        for j = 1:n
            class(i,j) = round(AP(i,j)/(2*lagd)) + 1;
            if class(i,j) < Lags + 2
                dx = nx(j) - nx(i);
                dy = ny(j) - ny(i) + 0.000001;
                t(i,j) = acot(dx/dy + 0.000001);
                if minf < t(i,j) && t(i,j) < maxf && AP(i,j) > eps
                    pointsinclass(class(i,j)) = pointsinclass(class(i,j)) + 1;
                    prwtovar(class(i,j)) = prwtovar(class(i,j)) + (abs(value(i)-value(j)))^0.5;
                end
                if minf - pi < t(i,j) && t(i,j) < maxf - pi && AP(i,j) > eps
                    pointsinclass(class(i,j)) = pointsinclass(class(i,j)) + 1;
                    prwtovar(class(i,j)) = prwtovar(class(i,j)) + (abs(value(i)-value(j)))^0.5;
                end
            end
        end
    end

    % Robust semivariogram estimator (Dowd)
    var = zeros(Lags+1, 1);
    secvar = zeros(Lags+1, 1);

    for i = 1:(Lags+1)
        secvar(i) = (prwtovar(i) / pointsinclass(i))^4;
        var(i) = secvar(i) / (0.494 / pointsinclass(i) + 0.457) / 2;
        if pointsinclass(i) < 25
            var(i) = NaN;
        end
    end

    % Lag distance centers
    distance = zeros(Lags+1, 1);
    for i = 2:Lags+1
        distance(i) = (i - 1) * 2 * lagd;
    end

    % Optional visualization
    if nargin > 6 && flag == 1
        fig = figure;
        axes1 = axes('Parent', fig, 'fontsize', 16);
        hold(axes1, 'all');
        plot(distance, var, 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 5);
        hold on;
        plot(0, 0, 'k.');
        xlabel('distance');
        ylabel('\gamma(r)');
        hold off;
    end

    % Remove NaN entries
    G = isnan(var);
    Variogram = var;
    Variogram(G == 1) = [];
    distance(G == 1) = [];
    Pairsperclass = pointsinclass;
    Pairsperclass(G == 1) = [];

    Tol = cputime - t0;

end

