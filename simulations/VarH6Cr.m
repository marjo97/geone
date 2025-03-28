function [Param, ERR, lags, varioz, lagsn, variom] = VarH6Cr(data, Nc, Nugesti, MDIS, DIS, Weighting, flag, Rs)
%   Fits an HCE cross-semivariogram model to two spatial variables.
%
%   This function estimates the parameters of the Hristopulos covariance model (HCE)
%   for a cross-variogram based on paired spatial data [x, y, Z1, Z2].
%
%   INPUTS:
%       data      : Nx4 matrix with columns [x, y, rf1, rf2]
%       Nc        : Number of lag classes
%       Nugesti   : 1 to estimate nugget, 0 otherwise (not functionally used)
%       MDIS      : Maximum cutoff distance as fraction of pairwise max (default = 0.425)
%       DIS       : Distance metric: 0 = spherical, 1 = Manhattan, 2 = Euclidean
%       Weighting : 0 = unweighted, 1 = weight by pairs, 2 = inverse semivariance weighting
%       flag      : 1 to enable plotting, 0 to disable
%       Rs        : Radius of the sphere (used if DIS == 0)
%
%   OUTPUTS:
%       Param     : Estimated HCE parameters [sill, range, nugget]
%       ERR       : Sum of squared errors between model and empirical values
%       lags      : Lag distances (in original units)
%       varioz    : Empirical cross-semivariogram values
%       lagsn     : Fine-resolution lag grid for plotting
%       variom    : Model values evaluated at lagsn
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
    rf2 = data(:,4);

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

    % Convert to internal H6 parameters: [V, b, nugget]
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
        [varioz, lags, npairs] = empeirnew(Nc, x, y, [rf, rf2], 0, MDIS, DIS);
    else
        [varioz, lags, npairs] = empeirnew(Nc, x, y, [rf, rf2], 0, MDIS, DIS, Rs);
    end

    %======================================================================
    %   DETERMINE THE OPTIMAL EXPONENTIAL SEMIVARIOGRAM MODEL
    %======================================================================
    % Least-squares error between empirical and model cross-variogram
    if Weighting == 1
        chiH6 = @(x, varioz, lags) ...
            sum(npairs .* (varioz - (spatial_cov(x, 0) - spatial_cov(x, lags))).^2);
    elseif Weighting == 2
        chiH6 = @(x, varioz, lags) ...
            sum((1 ./ varioz + 1e5 * eps) .* (varioz - (spatial_cov(x, 0) - spatial_cov(x, lags))).^2);
    else
        chiH6 = @(x, varioz, lags) ...
            sum((varioz - (spatial_cov(x, 0) - spatial_cov(x, lags))).^2);
    end

    Param = fmincon(@(x) chiH6(x, varioz, lags), beta0, [], [], [], [], LB, UB, [], options);
    C0 = Param(3);  % Nugget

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
    ERR = sum((variom_lc - varioz).^2);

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


