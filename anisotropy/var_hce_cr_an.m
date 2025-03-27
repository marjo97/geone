function [Param, ERR, lags, varioz, lagsn, variom] = var_hce_cr_an(data, Nc, Nugesti, MDIS, DIS, f, tole, Weighting, flag)
%   Estimates variogram model parameters using the HCE model.
%
%   This function estimates the parameters of a spatial variogram model
%   using a nonlinear least squares fit to an empirical semivariogram
%   computed from the input data.
%
%   INPUTS:
%       data      : Nx4 matrix with columns [x, y, rf, rf2]
%                   - x, y are spatial coordinates
%                   - rf, rf2 are two realizations of the variable
%       Nc        : Number of angular sectors or bins
%       Nugesti   : 1 to estimate the nugget effect, 0 to ignore
%       MDIS      : Maximum distance threshold (normalized), default = 0.425
%       DIS       : Distance computation method, 0 for manifolds, default = 2
%       f         : Angular aperture, default = pi/2
%       tole      : Angular tolerance, default = pi/2
%       Weighting : Weighting method:
%                   0 = unweighted least squares (default)
%                   1 = weighted by number of pairs
%                   2 = weighted by inverse semivariogram values
%       flag      : Plot flag (1 = plot results, 0 = no plot), default = 1
%
%   OUTPUTS:
%       Param     : Estimated model parameters [Sill, Range, Nugget]
%       ERR       : Sum of squared differences between model and empirical semivariogram
%       lags      : Bin distances used in empirical semivariogram
%       varioz    : Empirical semivariogram values
%       lagsn     : Fine-resolution lag distances for model plot
%       variom    : Modeled semivariogram values at lagsn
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
        Nugesti = 1; % Enable nugget estimation
    end

    if nargin < 5
        DIS = 2; % Default distance method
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
    %   LOAD DATA
    %======================================================================
    x = data(:, 1);
    y = data(:, 2);
    rf = data(:, 3);
    rf2 = data(:, 4);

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
    % beta01 contains: [sill, range, nugget]
    beta01 = [var(rf) * 0.9, 0.5, var(rf) / 10];
    LB1 = [var(rf) / 20, 0.01, eps];  % Lower bounds
    UB1 = [inf, 9, var(rf)];          % Upper bounds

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

    if DIS == 0
        Rs = 1; % Placeholder: Rs should be provided appropriately
        [varioz, lags, npairs] = EmpeirCV(Nc, f, tole, x, y, [rf, rf2], 0, MDIS, DIS, Rs);
    else
        [varioz, lags, npairs] = EmpeirCV(Nc, f, tole, x, y, [rf, rf2], 0, MDIS, DIS);
    end

    %======================================================================
    %   DEFINE OBJECTIVE FUNCTION FOR LEAST-SQUARES FIT
    %======================================================================
    % This function computes the squared difference between model and empirical semivariogram
    if Weighting == 1
        chiH6 = @(x, npairs, varioz, lags) sum(npairs .* (varioz - (spatial_cov(x, 0) - spatial_cov(x, lags))).^2);
    elseif Weighting == 2
        chiH6 = @(x, npairs, varioz, lags) sum((1 ./ varioz + 1e5 * eps) .* (varioz - (spatial_cov(x, 0) - spatial_cov(x, lags))).^2);
    else
        chiH6 = @(x, npairs, varioz, lags) sum((varioz - (spatial_cov(x, 0) - spatial_cov(x, lags))).^2);
    end

    % Wrapper for fmincon to pass fixed data
    chiH6_fixed = @(x) chiH6(x, npairs, varioz, lags);

    %======================================================================
    %   FIT VARIOGRAM MODEL USING CONSTRAINED OPTIMIZATION
    %======================================================================
    Param = fmincon(chiH6_fixed, beta0, [], [], [], [], LB, UB, [], options);
    C0 = Param(3);

    %======================================================================
    %   RESERVE NORMALIZATION FOR OUTPUT
    %======================================================================
    lags = lags * K;
    Param(2) = Param(2) * K;
    Param(1) = Param(1) * K^2;

    %======================================================================
    %   COMPUTE MODEL VALUES AT EMPIRICAL AND FINE-SCALE LAGS
    %======================================================================
    modH6 = @(betaH6, x) spatial_cov(betaH6, 0) - spatial_cov(betaH6, x);

    lagsn = linspace(100 * eps, max(lags), 200);
    variom = modH6(Param, lagsn);
    variom_lc = modH6(Param, lags);
    ERR = sum((variom_lc - varioz).^2);

    %======================================================================
    %   PLOTTING
    %======================================================================
    if flag ~= 0
        fig = figure;
        axes1 = axes('Parent', fig, 'fontsize', 16);
        grid(axes1, 'on');
        hold(axes1, 'all');
        plot(lags, varioz, 'o', 'MarkerSize', 9);   % Empirical semivariogram
        plot(lagsn, variom, 'k', 'LineWidth', 2);   % Fitted model
        plot(eps, eps, '.', 'MarkerSize', 2);       % Small marker to force zero start
        xlabel('distance r');
        ylabel('\gamma(r)');
        legend('Empirical', 'HCE', 'Location', 'northwest');
        title('HCE Variogram Model Fit to Empirical Semivariogram');
    end

    %======================================================================
    %   CONVERT MODEL PARAMETERS BACK TO INTERPRETABLE FORMAT
    %======================================================================
    b = Param(2);
    VV = Param(1);
    nug = Param(3);
    clear Param;

    % Convert from model-internal values to interpretable [Sill, Range, Nugget]
    Param(1) = VV * 0.1592 / (b^2);
    Param(2) = 2.5325 * b;
    Param(3) = nug;
end

