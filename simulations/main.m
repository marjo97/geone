%{
===============================================================================
    MAIN SCRIPT - Co-Kriging with HCE Covariance Model (Parametric Fitting)
===============================================================================

This script performs:
  1. Variogram modeling (direct and cross) using the HCE model
  2. Co-Kriging with manually set coregionalization matrix B
  3. Cross-validation with back-transformation using lookup tables
  4. Final prediction on a grid and Kriging map generation

APPLICATION:
  - Geostatistical analysis of two variables: Z1 (Al) and Z2 (Zn)

INPUT:
  - TDED.mat: Contains training data including:
      * X, Y: spatial coordinates
      * Z1: log-transformed values of Al
      * Z2: log-transformed values of Zn
      * Xp, Yp: grid prediction points
      * OV1, OV2: original (untransformed) Al and Zn values

  - LUTable.mat: Lookup tables for back-transforming predicted log-values
    into real values.

  - B matrix: User-defined coregionalization matrix for controlling
    covariance strength across and within variables.

VARIOGRAM MODELS (MODEL parameter):
  1 - Exponential
  2 - Gaussian
  3 - Spherical
  5 - HCE (Hyperbolic Covariance Model, Equation 46a)

DISTANCE METRICS (dist_model = 'minkowski', parameterized by N):
  N = 1     - Manhattan Distance
  N = 2     - Euclidean Distance
  N = 5     - Chebyshev Distance
  N = 1.5   - Minkowski Distance with exponent 1.5 (Intermediate)

  If DIS = 0, distances are computed on a spherical manifold using the
  spherefactory.m (from the Manopt toolbox). Ensure the Manopt package
  is installed when using DIS = 0.

OUTPUT:
  - Fitted variogram models (Param1, Param2, ParamCV)
  - R2: Cross-validation metrics (correlation and RMSE for Al and Zn)
  - Kriging predictions and maps for Al and Zn
  - Saved variogram parameter sets based on the distance model used

DEPENDENCIES:
  - MATLAB Toolboxes:
      * Statistics and Machine Learning Toolbox
      * Optimization Toolbox
  - External:
      * Manopt package (https://www.manopt.org/) for manifold distances
  - Custom functions:
      * VarH6, VarH6Cr, SOK_CV, SOK, Krigrids

USAGE:
  Adjust DIS and B to test different distance metrics and coregionalization
  assumptions. Results will be saved accordingly and used in final grid prediction.

===============================================================================
%}


clear; clc;

%% Load Data
load('TDED.mat'); % X, Y, Z1, Z2, Xp, Yp, OV1, OV2
MODEL = 5;        % Use H6 covariance model (fixed)

% Prepare data matrix
XT = [X Y Z1 Z2];
Nc = 15;          % Number of lags
DIS = 1;         % Distance metric: 1=Manhattan, 0=Sphere, 2=Euclidean
Rs = 4;          % Sphere radius (used if DIS==0)

% Adjust MDIS depending on distance metric
if DIS == 0
    MDIS = 0.415;
else
    MDIS = 0.215;
end

% Define B matrix (scaling of covariance matrices)
B = [0.25, 2.5; 40, 0.8125];

%% Estimate Variogram Models
fprintf('Fitting variogram models...\n');
[ParamCV, ~, ~, ~, ~, ~] = VarH6Cr(XT, Nc, 1, MDIS, DIS, 0, 1, Rs);
figure(1); title('Cross-Variogram');

[Param1, ~, ~, ~, ~, ~] = VarH6([X Y Z1], Nc, 1, MDIS, DIS, 0, 1, Rs);
figure(2); title('AL Direct Variogram');

[Param2, ~, ~, ~, ~, ~] = VarH6([X Y Z2], Nc, 1, MDIS, DIS, 0, 1, Rs);
figure(3); title('Zn Direct Variogram');

% Save variogram parameters based on distance type
if DIS == 1
    save ParamManh ParamCV Param1 Param2
elseif DIS == 0
    save ManifParam ParamCV Param1 Param2 MDIS Rs
elseif DIS == 2
    save ParamEucl ParamCV Param1 Param2 MDIS Rs
end

%% Co-Kriging Cross-Validation & Back-Transformation
fprintf('Running cross-validation...\n');
if DIS == 0
    MDIS = 1.585;
end

[R, EKT, PLG] = SOK_CV(XT, B, Param1, Param2, ParamCV, MDIS, DIS, MODEL, Rs);
load('LUTable.mat');

% Back-transform predictions using lookup tables
EKAL = EKT(:,1);
EKZn = EKT(:,2);
DAL = knnsearch(LUTAL(:,2), EKAL);
DZn = knnsearch(LUTZn(:,2), EKZn);

EKAL = LUTAL(DAL,1); EKAL(EKAL < 0) = 0;
EKZn = LUTZn(DZn,1); EKZn(EKZn < 0) = 0;

% Remove NaNs for comparison
K = isnan(EKT(:,1)); EKAL(K) = []; OV1(K) = [];
K = isnan(EKT(:,2)); EKZn(K) = []; OV2(K) = [];

% Compute error metrics
ERAL = EKAL - OV1;
ERZn = EKZn - OV2;
RMSE1 = sqrt(mean(ERAL.^2));
RMSE2 = sqrt(mean(ERZn.^2));

R2 = [corr(EKAL, OV1), corr(EKZn, OV2), RMSE1, RMSE2];

% Scatterplot
fig = figure;
axes1 = axes('Parent', fig, 'fontsize', 16); grid on; hold on;
plot(OV2, EKZn, '+');
plot(linspace(0,5,10), linspace(0,5,10), 'r');
xlabel('Observed Zn (ppm)'); ylabel('Predicted \hat{Zn} (ppm)');
title('Co-Kriging Prediction: Zn vs \hat{Zn}');

% Display results
disp('Correlation and RMSE (AL, Zn):');
disp(R2);

%% Final Prediction on Grid
fprintf('Running final co-kriging prediction...\n');
XTp = [Xp Yp];
minneigh = 3;

% Load appropriate parameters
if DIS > 5
    load('ChebysevParams.mat'); tit = 'CoKrigChe'; MDIS = 0.3;
elif DIS == 1
    load('ParamManh.mat'); tit = 'CoKrigMan'; MDIS = 0.5;
elif DIS == 2
    load('ParamEucl.mat'); tit = 'CoKrigEuc'; MDIS = 0.5;
else
    MDIS = 0.415; tit = 'CoKrigManifol';
end

% Perform co-kriging on grid
tic;
[EKT, Xk, Yk, ~, ~] = SOK(XT, XTp, B, Param1, Param2, ParamCV, MDIS, DIS, MODEL, minneigh);
toc;

% Back-transform predictions on grid
nx = length(Xk); ny = length(Yk);
EKAL = reshape(EKT(:,:,1), [], 1);
EKZn = reshape(EKT(:,:,2), [], 1);

DAL = knnsearch(LUTAL(:,2), EKAL);
DZn = knnsearch(LUTZn(:,2), EKZn);

DAL2 = LUTAL(DAL,1); DAL2(isnan(EKAL)) = nan;
DZn2 = LUTZn(DZn,1); DZn2(isnan(EKZn)) = nan;

EKAL = reshape(DAL2, ny, nx);
EKZn = reshape(DZn2, ny, nx);

% Plot kriging results
Krigrids(Xk, Yk, EKAL); title('Kriged AL');
Krigrids(Xk, Yk, EKZn); title('Kriged Zn');

disp('--- Co-Kriging process complete ---');

