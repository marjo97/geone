%{
    Co-Kriging Workflow with MLE, Detrending, and Cross-Validation
    ==================================================================

    This script performs the full geostatistical pipeline for spatial modeling and
    kriging estimation of geological or environmental data. The main steps include:

    1. Reading and cleaning input data from Excel
    2. Coordinate normalization
    3. Polynomial trend fitting and detrending
    4. Variogram parameter estimation using Maximum Likelihood Estimation (MLE)
    5. Empirical variogram calculation
    6. Cross-validation and error metrics computation
    7. Kriging prediction and result visualization

    -------------------------------
    MODEL Variogram Options:
    -------------------------------
    1 = Exponential
    2 = Gaussian
    3 = Spherical
    5 = HCE (Christopoulos 46a)
    6 = AHCE (Advanced HCE with K-Bessel function)

    -------------------------------
    Distance Model:
    -------------------------------
    Uses 'minkowski' distance via pdist2.

    The exponent N determines the specific metric:
    - N = 1     → Manhattan (city-block) distance
    - N = 2     → Euclidean distance
    - N = 5     → Chebyshev distance
    - N = 1.5   → Minkowski with fractional exponent

    -------------------------------
    Dependencies:
    -------------------------------
    - MATLAB Toolboxes:
        • Statistics and Machine Learning Toolbox (for `pdist2`, `knnsearch`)
        • Optimization Toolbox (for `fmincon`, `fminunc`)

    -------------------------------
    Output:
    -------------------------------
    - Parameter estimates
    - Empirical variogram
    - Cross-validation errors (ME, RMSE, ρ)
    - Kriging map of spatial predictions
%}
%% Clear workspace and load data
clear all; close all; clc;

disp('Reading data from Excel...');
file_path = 'DED_MARIAS.xlsx';
data = xlsread(file_path);

% Remove NaN values
disp('Cleaning data (removing NaN values)...');
g = isnan(data(:,6));
data(g,:) = [];

% Convert coordinates from meters to kilometers
X = data(:,2) / 1000;
Y = data(:,3) / 1000;
OVAL = data(:,6);
VAL = log(data(:,6));  % Log-transform the values

%% Generate Meshgrid
disp('Generating meshgrid...');
min_X = min(X); max_X = max(X);
min_Y = min(Y); max_Y = max(Y);

step_size = 0.03;
[XI, YI] = meshgrid(min_X:step_size:max_X, min_Y:step_size:max_Y);
[gr, st] = size(XI);

Xp = reshape(XI, gr*st, 1);
Yp = reshape(YI, gr*st, 1);

MODEL = 5;
dist_model = 'minkowski';
N = 2;

%% Detrend Data
disp('Detrending data...');
[Fluct, Mx, Lintp, PolyTren] = detrend(X, Y, VAL, 2);
MVAL = [ones(length(Xp),1), Xp, Yp, Xp.^2, Yp.^2, Xp.*Yp] * PolyTren;

Xk = unique(Xp);
Yk = unique(Yp);
MVAL = reshape(MVAL, gr, st);

%% Maximum Likelihood Estimation (MLE)
disp('Starting Maximum Likelihood Estimation (MLE)...');

% Define parameter bounds
if MODEL == 6
    beta0 = [1/500 10 0.1 0];
    LB = [var(VAL)/10^4 0.01 0.01 eps];
    UB = [var(VAL) 100 100 var(VAL)/2];
else
    beta0 = [0.9 0.1 eps];
    LB = [0.3 0.05 eps];
    UB = [1.5 0.3 0.5];
end


% Define optimization options
options = optimset('Display', 'iter', 'TolX', 1e-8, 'TolFun', 1e-7, 'MaxIter', 1000);

disp('Running fmincon optimization...');
% Try fmincon with inline function
try
    Param = fmincon(@(beta) maximum_likelihood(beta, [X, Y, Fluct], MODEL, N), ...
                    beta0, [], [], [], [], LB, UB, [], options);
catch
    disp('fmincon failed. Trying fminunc instead...');
    disp('Caution: unconstrained covariance parameters may lead to unrealistic correlation range or sill.');
    Param = fminunc(@(beta) maximum_likelihood(beta, [X, Y, Fluct], MODEL, N), ...
                    beta0, options);
end

disp('Optimization complete. Estimated parameters:');
disp(Param);

%% Empirical Variogram Computation
disp('Computing empirical variogram...');
Nc = 15;
Nugesti = 1;

b = Param(2) / 2.506;
V = 6.281 * b^2 * Param(1);
Param2 = [V, b, Param(3)];

[varioz, lags, pairs] = emp_var(Nc, pi/2, pi/2, X, Y, Fluct, 0, 0.5, dist_model, N);

%% Cross-validation & Error Analysis
disp('Performing cross-validation...');
NERAD = 0.8;
[ECV, ~, PLG, Err, Ltot] = crossval(X, Y, Fluct, Param, MODEL, NERAD, [], dist_model, N);

ECV2 = ECV + [ones(length(X),1), X, Y, X.^2, Y.^2, X.*Y] * PolyTren;
ECV2 = exp(ECV2);

G = isnan(ECV2);
ECV2(G) = [];
OVAL2 = OVAL(~G);
Err = ECV2 - OVAL2;

disp('After back transformation:');
ME = mean(Err)
RMSE = sqrt(mean(Err.^2))
rho = corr(OVAL2, ECV2)

%% Kriging Estimation
disp('Performing Kriging estimation...');
[EKT, Xk, Yk, ~, PLG] = ordkrig(Xp, Yp, X, Y, Fluct, Param, MODEL, NERAD, 3, dist_model, N);
KREST = MVAL + EKT;
KREST2 = exp(KREST);

% Display Kriging result (Commented out to prevent figures)
Krigrids(Xk, Yk, KREST2);

disp('sigma^2, correlation range, nugget:');
disp(Param);

disp('Process completed successfully!');

