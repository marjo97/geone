%{
    ============================================================================
       VARIOGRAM ANISOTROPY DETECTION & CO-KRIGING ANALYSIS FOR Pb AND Zn
    ============================================================================

    This script performs a complete geostatistical anisotropy analysis and
    co-kriging modeling for two variables: Pb and Zn.

    The workflow includes:
    ---------------------------------------------------------------------------
    PART 1: VARIOGRAM ANISOTROPY DETECTION
        - Directional variograms are calculated for multiple angles (0 to π).
        - Anisotropy is detected by fitting ellipses to directional range values.
        - Anisotropic parameters (major axis, minor axis, rotation angle) are
          extracted for each variable (Pb, Zn) and their cross-variogram (Pb-Zn).
        - Isotropic variogram parameters are also computed for comparison.

    PART 2: CO-KRIGING
        - Both isotropic and anisotropic variogram parameters are used in
          ordinary co-kriging (via SOK_CV and SOK_CVAn).
        - Co-kriging results are returned including predictions and cross-validation
          metrics such as RMSE and correlation coefficient.

    -------------------------------
    INPUT:
    -------------------------------
    - DEDGA.mat: Contains spatial coordinates and variable values (Pb and Zn).
    - Parameters:
        Lags       → Number of lag classes for variogram
        MDIS       → Maximum variogram cutoff as a % of maximum pairwise distance
        DIS        → Distance power for Minkowski metric (default = 2)
        Rs         → Sphere radius (used if manifold distances are implemented)
        flag       → Toggle for plotting (0 = off, 1 = on)

    -------------------------------
    OUTPUT:
    -------------------------------
    - `Param1A`, `Param2A`, `ParamCVA`: Anisotropic variogram parameters for Pb, Zn, Pb-Zn
    - `Param1`, `Param2`, `ParamCV`: Isotropic variogram parameters
    - Saved output file: `VarioParam.mat` with all the above parameters
    - Rose diagrams (polar plots) of directional variograms with ellipse fit
    - Anisotropic and isotropic co-kriging results using the fitted parameters
    - Prediction quality metrics `R_Is` and `R_An`

    ============================================================================
    Dependencies:
    ============================================================================
    - MATLAB Toolboxes:
        • Statistics and Machine Learning Toolbox (for `pdist2`, `knnsearch`)
        • Optimization Toolbox (for `fmincon`, `fminunc`)
    - External Required Package:
        • [Manopt Toolbox](https://www.manopt.org)
          Required for manifold operations using `spherefactory.m`
          Install via:
              git clone https://www.manopt.org
    - Custom functions:
        * var_hce_an.m
        * var_hce_cr_an.m
        * ellip.m (parametric ellipse function)
        * SOK_CV.m
        * SOK_CVAn.m
    ============================================================================
%}

clear
format shortG
load('DEDGA.mat');  % Load dataset (coordinates, Pb, Zn values)

%% Parameters
Lags = 14;
X2 = DEDN(:,1);
Y2 = DEDN(:,2);
Zn = DEDN(:,4);
Pb = DEDN(:,3);
PbZn = [Pb Zn];
MDIS = 0.35;     % Max pair distance as % of max distance
DIS = 2;         % Distance metric (2 = Euclidean)
Rs = 1;          % Radius for spherical manifold
flag = 0;        % Plotting toggle

%=======================================================================
%   PART 1 - INVESTIGATE ANISOTROPY USING DIRECTIONAL VARIOGRAMS
%=======================================================================

% Tolerance for direction sector (45° = π/4)
tole = pi/4;

% Loop over directions (0 to 180 degrees in 4° steps)
EP = 0;
for f = 0 : 4*pi/180 : pi
    EP = EP + 1;
    % Variogram for Pb
    [Param1(EP,1:3), ~, ~, ~, ~, ~] = var_hce_an([X2 Y2 Pb], Lags, 1, MDIS, DIS, f, tole, 0, flag);
    % Variogram for Zn
    [Param2(EP,1:3), ~, ~, ~, ~, ~] = var_hce_an([X2 Y2 Zn], Lags, 1, MDIS, DIS, f, tole, 0, flag);
    % Cross-variogram Pb-Zn
    [Param12(EP,1:3), ~, ~, ~, ~, ~] = var_hce_cr_an([X2 Y2 Pb Zn], Lags, 1, MDIS, DIS, f, tole, 0, flag);
end

% Prepare rose plot input for ellipse fitting
K = (0 : 4*pi/180 : pi)'; % Direction angles (radians)
% Append direction + pi to handle full 0–2pi range
APOT1 = [K Param1(:,2)];
APOT2 = [K Param2(:,2)];
APOT12 = [K Param12(:,2)];

APOT2(46:91,1) = APOT2(1:46,1) + pi;
APOT2(46:91,2) = APOT2(1:46,2);
APOT1(46:91,1) = APOT1(1:46,1) + pi;
APOT1(46:91,2) = APOT1(1:46,2);
APOT12(46:91,1) = APOT12(1:46,1) + pi;
APOT12(46:91,2) = APOT12(1:46,2);

close all  % Close existing figures

% Helper Function for Ellipse Fitting
TT = @(x, P1, P2) sum(1000 * (P1 - ellip(x(1), x(2), P2 + x(3))).^2);

%======================================================================
% ********* Pb ************
%======================================================================
G = isnan(APOT1(:,2));
K1 = APOT1(G == 0,1);
K2 = APOT1(G == 0,2);

beta0 = [median(Param1(:,2)) median(Param1(:,2)) pi/4];
UB = [max(Param1(:,2)) * 2, max(Param1(:,2)) * 1.5, pi];
LB = [min(Param1(:,2)) / 2, min(Param1(:,2)) / 3, 0];

% Define optimization settings
options = optimset('display', 'final', 'TolX', 1e-4, 'TolFun', 1e-3, ...
   'MaxFunEvals', 1e5, 'MaxIter', 1e5);

% Perform constrained optimization to fit elliptical parameters
% TT is the objective function; it minimizes the difference between model and data
ParamPb = fmincon(@(x) TT(x, K2, K1), beta0, [], [], [], [], LB, UB, [], options);

% Extract ellipse parameters from optimization result
a = ParamPb(1);
b = ParamPb(2);

% Generate angles for plotting the ellipse
the = (2*pi/360:2*pi/360:2*pi);
% Generate ellipse values using parameters a and b
bb = ellip(a, b, the);

% Plotting results
figure(1)
polar(APOT1(:,1), APOT1(:,2), '+');
hold on
polar(the + ParamPb(3), bb, '.');
title('Pb Variogram Rose');
hold off;

% Display results
disp('Results a, b, theta - Pb')
theta = ParamPb(3);
Anis1 = [a b theta];    % Store anisotropy parameters
theta = rad2deg(theta); % Convert angle to degrees

clear K2 K1 G           % Clean up temporary variables

%======================================================================
% ********* Zn ************
%======================================================================
G = isnan(APOT2(:,2));
K1 = APOT2(G == 0,1);
K2 = APOT2(G == 0,2);

beta0 = [median(Param2(:,2)) median(Param2(:,2)) pi/4];
UB = [max(Param2(:,2)) * 2, max(Param2(:,2)) * 1.5, pi];
LB = [min(Param2(:,2)) / 2, min(Param2(:,2)) / 3, 0];

% Perform constrained optimization to find best-fit ellipse
% TT is the objective function; it takes params x, and data K2 (radii), K1 (angles)
ParamZn = fmincon(@(x) TT(x, K2, K1), beta0, [], [], [], [], LB, UB, [], options);

% Extract the optimized ellipse parameters
a = ParamZn(1);
b = ParamZn(2);

% Generate ellipse points using the fitted parameters
bb = ellip(a, b, the);

% Plot the polar data and the fitted ellipse
figure(2)
polar(APOT2(:,1), APOT2(:,2), '+')
hold on
polar(the + ParamZn(3), bb, '.')
title('Zn Variogram Rose')
hold off

% Display the results
disp('Results a, b, theta - Zn')
theta = ParamZn(3);
Anis2 = [a b theta];    % Store anisotropy parameters for Zn
theta = rad2deg(theta); % Convert angle from radians to degrees

clear K2 K1 G           % Clear temporary variables

%======================================================================
% ********* Pb - Zn ************
%======================================================================
G = isnan(APOT12(:,2));
K1 = APOT12(G == 0,1);
K2 = APOT12(G == 0,2);

beta0 = [median(Param12(:,2)) median(Param12(:,2)) pi/4];
UB = [max(Param12(:,2)) * 2, max(Param12(:,2)) * 1.5, pi];
LB = [min(Param12(:,2)) / 2, min(Param12(:,2)) / 3, 0];

% Run constrained optimization to fit an ellipse to the cross-variogram data
ParamPbZn = fmincon(@(x) TT(x, K2, K1), beta0, [], [], [], [], LB, UB, [], options);

% Extract ellipse parameters from optimization result
a = ParamPbZn(1);
b = ParamPbZn(2);

% Generate ellipse data points using fitted parameters
bb = ellip(a, b, the);

% Plot polar representation of the cross-variogram data and fitted ellipse
figure(3)
polar(APOT12(:,1), APOT12(:,2), '+')
hold on
polar(the + ParamPbZn(3), bb, '.')
title('Pb-Zn Cross-variogram Rose')
hold off

% Display results
disp('Results a, b, theta - Pb-Zn')
theta = ParamPbZn(3);
AnisCV = [a b theta];
theta = rad2deg(theta);

% Save Anisotropic Parameters
Param1A = [median(Param1(:,1)), Anis1(1), Anis1(2), median(Param1(:,3))];
Param2A = [median(Param2(:,1)), Anis2(1), Anis2(2), median(Param2(:,3))];
ParamCVA = [median(Param12(:,1)), AnisCV(1), AnisCV(2), median(Param12(:,3))];

% Compute Isotropic Parameters (π/2 tolerance = isotropic)
f = pi/2;
tole = pi/2;

[Param1, ~, ~, ~, ~, ~] = var_hce_an([X2 Y2 Pb], Lags, 1, MDIS, DIS, f, tole, 0, flag);
[Param2, ~, ~, ~, ~, ~] = var_hce_an([X2 Y2 Zn], Lags, 1, MDIS, DIS, f, tole, 0, flag);
[ParamCV, ~, ~, ~, ~, ~] = var_hce_cr_an([X2 Y2 Pb Zn], Lags, 1, MDIS, DIS, f, tole, 0, flag);

% Save all parameters
save VarioParam Param1 Param1A Param2 Param2A ParamCV ParamCVA

%=======================================================================
%   PART 2 - CO-KRIGING
%=======================================================================
load('VarioParam.mat');

B = [1 3; 2 1];  % Coregionalization matrix

% Isotropic Co-Kriging
[R_Is, EKT, PLG] = SOK_CV(DEDN, B, Param1, Param2, ParamCV, 0.3, 2, 5);

% Anisotropic Co-Kriging
[R_An, EKT, PLG] = SOK_CVAn(DEDN, B, Param1A, Param2A, ParamCVA, 0.25, 2, 5);

