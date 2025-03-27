function [Param, ERR, lags, varioz, lagsn, variom] = var_hce_an(data, Nc, Nugesti, MDIS, DIS, f, tole, Weighting, flag)
%   Fits an HCE semivariogram model to spatial data using least squares optimization.
%
%   This function estimates the parameters of a spatial semivariogram
%   using the HCE model, based on an empirical semivariogram calculated
%   from input spatial data.
%
%   INPUTS:
%       data      : Nx3 matrix with columns [x, y, rf]
%                   - x, y : spatial coordinates
%                   - rf   : scalar field or variable of interest
%       Nc        : Number of angular sectors/bins
%       Nugesti   : 1 to include nugget effect in estimation, 0 otherwise
%       MDIS      : Maximum normalized distance to consider (default = 0.425)
%       DIS       : Distance computation mode (default = 2)
%       f         : Angular aperture (radians), default = pi/2
%       tole      : Angular tolerance, default = pi/2
%       Weighting : 0 = no weighting, 1 = weight by number of pairs,
%                   2 = weight by inverse semivariogram values
%       flag      : 1 to plot results, 0 otherwise
%
%   OUTPUTS:
%       Param     : Estimated [Sill, Range, Nugget] of the HCE model
%       ERR       : Sum of squared errors between model and empirical semivariogram
%       lags      : Lag distances (bins) from empirical variogram
%       varioz    : Empirical semivariogram values
%       lagsn     : Fine-resolution lag values for plotting
%       variom    : HCE model semivariogram values evaluated at lagsn
%
    %======================================================================
    % HANDLE DEFAULT ARGUMENTS
    %======================================================================
    if nargin < 4
        MDIS = 0.425;
    end
    if MDIS > 1
        MDIS = 1;
    end
    if nargin > 2 && Nugesti ~= 0
        Nugesti = 1;
    end
    if nargin < 5
        DIS = 2;
    end
    if nargin < 7
        tole = pi / 2;
        f = pi / 2;
    end
    if nargin < 8
        Weighting = 0;
    end
    if nargin < 9
        flag = 1;
    end

    %======================================================================
    %   LOAD SPATIAL COORDINATES AND VALUES
    %======================================================================
    x = data(:, 1);
    y = data(:, 2);
    rf = data(:, 3);

    %======================================================================
    %   NORMALIZE COORDINATES
    %======================================================================
    % Normalization helps with numerical stability in distance computations
    K = std(x) / 2 + std(y) / 2;
    x = (x - mean(x)) / K;
    y = (y - mean(y)) / K;

    %======================================================================
    %   INITIALIZE PARAMETERS FOR OPTIMIZATION
    %======================================================================
    beta01 = [var(rf) * 0.9, 0.5, var(rf) / 10];  % Initial guess
    LB1 = [var(rf) / 20, 0.01, eps];              % Lower bounds
    UB1 = [inf, 9, var(rf)];                      % Upper bounds

    % Convert initial guesses to internal parameter space
    b = beta01(2) / 2.5325;
    VV = beta01(1) * b^2 / 0.1592;
    beta0 = [VV, b, beta01(3)];

    % Convert bounds to internal parameter space
    b = LB1(2) / 2.5325;
    VV = LB1(1) * b^2 / 0.1592;
    LB = [VV, b, LB1(3)];

    b = UB1(2) / 2.5325;
    VV = UB1(1) * b^2 / 0.1592;
    UB = [VV, b, UB1(3)];

    %======================================================================
    %   ESTIMATE EMPIRICAL SEMIVARIOGRAM
    %======================================================================
    options = optimset('display', 'final', 'TolX', 1e-4, 'TolFun', 1e-3, ...
        'MaxFunEvals', 1e5, 'MaxIter', 1e5);

    [varioz, lags, npairs] = EmpeirvarD(Nc, f, tole, x, y, rf, 0, MDIS, DIS);

    %======================================================================
    %   DEFINE OBJECTIVE FUNCTION FOR LEAST-SQUARES FIT
    %======================================================================
    % This function computes the squared difference between model and empirical semivariogram
    if Weighting == 1
        chiH6 = @(x, P2, P3) sum(P3 .* (P2 - (spatial_cov(x, 0) - spatial_cov(x, P3))).^2);
    elseif Weighting == 2
        chiH6 = @(x, P2, P3) sum((1 ./ P2 + 10^5 * eps) .* (P2 - (spatial_cov(x, 0) - spatial_cov(x, P3))).^2);
    else
        chiH6 = @(x, P2, P3) sum((P2 - (spatial_cov(x, 0) - spatial_cov(x, P3))).^2);
    end

    %======================================================================
    %   FIT VARIOGRAM MODEL USING CONSTRAINED OPTIMIZATION
    %======================================================================
    Param = fmincon(@(x) chiH6(x, varioz, lags), beta0, [], [], [], [], LB, UB, [], options);
    C0 = Param(3);

    %======================================================================
    %   RESERVE COORDINATE NORMALIZATION TO ORIGINAL SCALE
    %======================================================================
    lags = lags * K;
    Param(2) = Param(2) * K;
    Param(1) = Param(1) * K^2;

    %======================================================================
    %   COMPUTE MODEL VALUES AT EMPIRICAL AND FINE-SCALE LAGS
    %======================================================================
    modH6 = @(betaH6, x) spatial_cov(betaH6, 0) - spatial_cov(betaH6, x);

    % Compute Model Variogram
    lagsn = linspace(100 * eps, max(lags), 200);
    variom = modH6(Param, lagsn);
    variom_lc = modH6(Param, lags);
    ERR = sum((variom_lc - varioz).^2);

    %======================================================================
    %   PLOTTING
    %======================================================================
    if flag ~= 0
        figure;
        axes1 = axes('fontsize', 16);
        grid on;
        hold on;
        plot(lags, varioz, 'o', 'MarkerSize', 9);
        plot(lagsn, variom, 'k', 'LineWidth', 2);
        xlabel('Distance r');
        ylabel('\gamma(r)');
        legend('Empirical', 'HCE', 'Location', 'northwest');
        title('HCE Variogram Model Fit to Empirical Semivariogram');
        hold off;
    end

    %======================================================================
    %   CONVERT MODEL PARAMETERS BACK TO INTERPRETABLE FORMAT
    %======================================================================
    b = Param(2);
    VV = Param(1);
    nug = Param(3);
    Param = [VV * 0.1592 / (b^2), 2.5325 * b, nug]; % [Sill, Range, Nugget]
end

