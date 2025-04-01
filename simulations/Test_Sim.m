% =========================================================================
%  CONDITIONAL SIMULATION USING CO-KRIGING (HCE Model)
% =========================================================================
%
% This script performs conditional simulation for two spatial variables
% (Z1 = Al, Z2 = Zn) based on the co-kriging framework using the HCE
% (Hyperbolic Covariance Equation) model. It simulates multiple realizations
% honoring the input covariance model, performs co-kriging, and computes
% conditional simulations from the difference between unconditional and
% conditional realizations.
%
% INPUT:
%   - TDED.mat: Contains spatial training data (X, Y, Z1, Z2)
%   - ParamEucl.mat: Fitted variogram parameters for the Euclidean case
%   - SqrtCx.mat (optional): Saved Cholesky square root of full covariance
%
% OUTPUT:
%   - TEMP.mat: Contains time stats and conditional simulations
%   - Kriging maps and simulated fields
%
% -------------------------------------------------------------------------

clear; clc;

% ----------------------- Load Required Data ------------------------------
load('TDED.mat');   % Load spatial data: X, Y, Z1 (Al), Z2 (Zn)
load('ParamEucl.mat'); % Load model parameters (Param1, Param2, ParamCV)

RASE = 100; rng(RASE);   % For reproducibility
nsim = 10;               % Number of simulations

% ----------------------- Define Grid for Prediction ----------------------
[Xp, Yp] = meshgrid(0:0.3:14.5, 0:0.3:9.5);
Xp = Xp(:); Yp = Yp(:);  % Flatten grid coordinates

nX = length(unique(Xp));
nY = length(unique(Yp));
LOCG = [Xp Yp];          % Grid locations (G)
LOCD = [X Y];            % Data locations (D)

DATA = [LOCD Z1 Z2];     % Combine coordinates and values
LOCS = [LOCG; LOCD];     % All spatial locations (G + D)

N = size(LOCS,1);
NG = nX * nY;
ND = length(Y);

% ------------------ Initial Co-Kriging at Grid Locations -----------------
disp('Running initial co-kriging at grid locations...');
t0 = tic;

DIS     = 10;
MDIS    = 0.215;
Nc      = 15;
MODEL   = 5;
maxdis  = 0.5;
minneigh = 3;

B = [0.25 2.5; 40 0.8125]; % Coregionalization matrix

[EKT, Xk, Yk, SF, PLG] = SOK(DATA, LOCG, B, Param1, Param2, ParamCV, maxdis, DIS, MODEL, minneigh);
nx = length(Xk);
ny = length(Yk);

EKAL = reshape(EKT(:,:,1), nx*ny, 1);
EKZn = reshape(EKT(:,:,2), nx*ny, 1);

XKIT = [LOCG EKAL EKZn];   % Initial kriging result (X-yellow)

T1 = toc(t0);

% ------------------------ Unconditional Simulation -----------------------
disp('Generating unconditional simulations...');

taba  = Param1(1) + Param1(3); % Total sill for Al
taba2 = Param2(1) + Param2(3); % Total sill for Zn

if exist('SqrtCx.mat', 'file') == 2
    load SqrtCx;
    u = randn(2*N, nsim);  % Random vectors for 2 variables
    S = SqrtCx*u;
else
    B11 = B(1,1); B12 = B(1,2); B21 = B(2,1); B22 = B(2,2);

    Ccv = CovMat(LOCS(:,1), LOCS(:,2), MODEL, ParamCV, DIS);
    C1  = CovMat(LOCS(:,1), LOCS(:,2), MODEL, Param1, DIS);
    C2  = CovMat(LOCS(:,1), LOCS(:,2), MODEL, Param2, DIS);

    Cx = [B11*C1, B12*Ccv; B21*Ccv, B22*C2];
    save Cx Cx;

    disp('Generating square root of covariance matrix...');
    SqrtCx = sqrtm(Cx);  % Matrix square root
    save SqrtCx SqrtCx;

    u = randn(2*N, nsim);
    S = SqrtCx * u;
end

Z1 = real(S(1:N,:));
Z2 = real(S(N+1:end,:));

% Normalize variance to match sill
Z1 = Z1 .* sqrt(taba ./ var(Z1));
Z2 = Z2 .* sqrt(taba2 ./ var(Z2));

XuS = [LOCS Z1 Z2];   % Full unconditional simulation (X-red)

T2 = toc(t0) - T1;

% ------------------- Second Co-Kriging (Simulated Data) ------------------
disp('Running co-kriging for simulated realizations...');

XPRA = zeros(nX*nY, nsim*2 + 2); % Green X (predicted from simulation)

for i = 1:nsim
    XuD = XuS(nX*nY+1:end, [1:2, i+2, i+nsim+2]); % Use simulated training data

    [EKT2, ~, ~, ~, ~] = SOK(XuD, LOCG, B, Param1, Param2, ParamCV, maxdis, DIS, MODEL, minneigh);

    EKAL2 = reshape(EKT2(:,:,1), nx*ny, 1);
    EKZn2 = reshape(EKT2(:,:,2), nx*ny, 1);

    XPRA(:, i+2)         = EKAL2;
    XPRA(:, i+nsim+2)    = EKZn2;
end

XPRA(:,1:2) = LOCG;
T3 = toc(t0) - T2;

% -------------------- Conditional Simulation Calculation ------------------
disp('Calculating conditional simulations...');

XC = zeros(nX*nY, nsim*2 + 2); % Conditional simulated values

for i = 1:nsim
    XC(:, i+2)         = XuS(1:nX*nY, i+2)       - XPRA(:, i+2)       + XKIT(:,3); % Al
    XC(:, i+nsim+2)    = XuS(1:nX*nY, i+nsim+2)  - XPRA(:, i+nsim+2)  + XKIT(:,4); % Zn
end

XC(:,1:2) = LOCG;
T4 = toc(t0) - T3;

% ------------------------- Save Results ----------------------------------
save TEMP T2 XPRA;

% ------------------------ Visualization ----------------------------------
disp('Visualizing one conditional realization...');
MARCH = 5;  % Choose simulation index

KRAL = reshape(XC(:,MARCH+2), ny, nx);   % Al
KRZn = reshape(XC(:,MARCH+nsim+2), ny, nx); % Zn

Krigrids(Xk, Yk, KRAL);
title('Conditional Simulation - AL');

Krigrids(Xk, Yk, KRZn);
title('Conditional Simulation - Zn');

disp('--- Conditional simulation complete ---');