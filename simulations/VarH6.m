function [Param, ERR, lags, varioz, lagsn, variom] = VarH6(data, Nc, Nugesti, MDIS, DIS, Weighting, flag, Rs)
%   Fits an HCE (Hristopulos) semivariogram model to spatial data.
%
%   This function estimates the parameters of the H6 spatial covariance model
%   by fitting it to an empirical semivariogram derived from spatial data.
%   It supports optional weighting schemes and both Euclidean and spherical
%   distance metrics.
%
%   INPUTS:
%       data      : Nx3 matrix [x, y, value]
%       Nc        : Number of lag classes
%       Nugesti   : 1 to include nugget effect, 0 otherwise (not used further)
%       MDIS      : Maximum distance fraction (default = 0.425)
%       DIS       : Distance metric (1 = Manhattan, 2 = Euclidean, 0 = spherical)
%       Weighting : 0 = no weighting, 1 = weighted by pairs, 2 = weighted by 1/semivariance
%       flag      : 1 to display plot, 0 to suppress
%       Rs        : Sphere radius (only used if DIS == 0)
%
%   OUTPUTS:
%       Param     : Fitted model parameters [sill, range, nugget]
%       ERR       : Sum of squared errors between model and empirical variogram
%       lags      : Lag distances (in original scale)
%       varioz    : Empirical semivariogram values
%       lagsn     : Dense lag grid for plotting
%       variom    : Model-predicted semivariogram on lagsn
%

    %======================================================================
    %   HANDLE DEFAULT ARGUMENTS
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
    if nargin < 6
        Weighting = 0;
    end
    if nargin < 7
        flag = 1;
    end

    %======================================================================
    %   LOAD DATA
    %======================================================================
    x = data(:,1);
    y = data(:,2);
    rf = data(:,3);

    % Normalize coordinates for numerical stability
    K = (std(x) + std(y)) / 2;
    x = (x - mean(x)) / K;
    y = (y - mean(y)) / K;

    %======================================================================
    %   INITIALIZE PARAMETERS
    %======================================================================
    % External param: [sill, range, nugget]
    beta01 = [var(rf) * 0.9, 0.5, var(rf) / 10];
    LB1 = [var(rf) / 20, 0.01, eps];
    UB1 = [inf, 9, var(rf)];

    % Convert to internal HCE model parameters [V, b, nugget]
    b = beta01(2) / 2.5325;
    VV = beta01(1) * b^2 / 0.1592;
    beta0 = [VV, b, beta01(3)];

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
       'MaxFunEvals', 10^5, 'MaxIter', 10^5);

    if DIS > 0
        [varioz, lags, npairs] = EmpeirvarD(Nc, x, y, rf, 0, MDIS, DIS);
    else
        [varioz, lags, npairs] = EmpeirvarD(Nc, x, y, rf, 0, MDIS, DIS, Rs);
    end

    %======================================================================
    %   DETERMINE THE OPTIMAL EXPONENTIAL SEMIVARIOGRAM MODEL
    %======================================================================
    if Weighting == 1
        % Weight by number of pairs in each lag bin
        chiH6 = @(x, varioz, lags) ...
            sum(npairs .* (varioz - (spatial_cov(x, 0) - spatial_cov(x, lags))).^2);
    elseif Weighting == 2
        % Weight by inverse of semivariance values (stabilizes high-variance bins)
        chiH6 = @(x, varioz, lags) ...
            sum((1 ./ varioz + 1e5 * eps) .* (varioz - (spatial_cov(x, 0) - spatial_cov(x, lags))).^2);
    else
        % Unweighted least-squares fit
        chiH6 = @(x, varioz, lags) ...
            sum((varioz - (spatial_cov(x, 0) - spatial_cov(x, lags))).^2);
    end

    % Param = [V, b, nugget] in internal HCE form
    Param = fmincon(@(x) chiH6(x, varioz, lags), beta0, [], [], [], [], LB, UB, [], options);

    % Extract estimated nugget effect
    C0 = Param(3);

    %======================================================================
    %   REVERSING AND PLOTTING
    %======================================================================
    % Convert parameters and lags back to original scale
    lags = lags * K;
    Param(2) = Param(2) * K;
    Param(1) = Param(1) * K.^2;

    % Compute fitted variogram model
    modH6 = @(betaH6, x) (spatial_cov([betaH6], 0) - spatial_cov([betaH6], x));
    lagsn = linspace(100 * eps, max(lags), 200);
    variom = modH6(Param, lagsn);
    variom_lc = modH6(Param, lags);
    ERR = sum((variom_lc - varioz).^2);   % Model fit error

    if flag ~= 0
        figure;
        grid on;
        hold on;
        set(gca, 'fontsize', 16);
        plot(lags, varioz, 'o', 'MarkerSize', 9);
        plot(lagsn, variom, 'k', 'LineWidth', 2);
        plot(eps, eps, '.', 'MarkerSize', 2);
        xlabel('Distance r');
        ylabel('\gamma(r)');
        legend('Empirical', 'HCE', 'Location', 'northwest');
        title('HCE Variogram Model Fit to Empirical Semivariogram');
    end

    %======================================================================
    %   FINAL HCE PARAMETERS
    %======================================================================
    % Convert internal HCE parameters back to [Sill, Range, Nugget]
    b = Param(2);
    VV = Param(1);
    nug = Param(3);
    clear Param
    Param(1) = VV * 0.1592 / (b^2);
    Param(2) = 2.5325 * b;
    Param(3) = nug;

end

