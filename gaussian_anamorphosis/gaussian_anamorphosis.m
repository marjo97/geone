%{
    Octave-Compatible Code for Gaussian Anamorphosis (GA) Processing
    ----------------------------------------------------------------
    Version: 8.3.0
    Date: [February 2025]

    Description:
    This script applies Gaussian Anamorphosis (GA) transformation to Alum
    and Zn variables from the dataset 'DED.mat'. It uses the kernel density
    cumulative estimator (KDCE) for anamorphosis transformation. The transformed
    values are saved for further geostatistical analysis.

    Functionalities:
    - Loads data from 'DED.mat'
    - Applies Gaussian Anamorphosis transformation
    - Saves results in 'DED_GAL.mat' and 'LUTable.mat'
    - Provides helper functions for single-variable transformation and
      correlation comparison before and after transformation.

    Requirements:
    - Octave version >= 4.0
    - Statistics package (`pkg load statistics`)

    Usage:
    Run the script to process data and save results. Use the provided
    functions `GA(Z)` and `compare_rho(Z1, Z2)` for additional analysis.
%}

% Clear workspace and format output
clear;
clc;
format shortg;

% Load necessary packages
pkg load statistics; % Load statistical functions

%% Load Data
% Load the dataset containing spatial data (X, Y) and variables (Alum, Zn)
% Ensure 'DED.mat' contains the required variables before running the script
load('DED.mat');

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Apply Gaussian Anamorphosis to Alum and Zn variables
% -------------------------------------------
% The function `GA_KDCE` performs Gaussian anamorphosis using kernel density estimation

% Apply transformation to Alum variable
[DEDN, LUTAL, h] = GA_KDCE([X Y Alum], 'Triw', 20000, 0);
DEDAL = DEDN; % Store transformed Alum variable

% Apply transformation to Zn variable
[DEDN, LUTZn, h] = GA_KDCE([X Y Zn], 'Triw', 20000, 0);
DEDZn = DEDN; % Store transformed Zn variable

% Save results
% The transformed data and lookup tables are saved for later analysis
GA = 1; % Flag to indicate GA transformation applied
save DED_GAL.mat DEDAL DEDZn GA Xp Yp NOTES; % Save transformed data
save LUTable.mat LUTAL LUTZn; % Save lookup tables


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Case 1: Univariate Gaussian Anamorphosis
% -------------------------------------------
% This function applies Gaussian Anamorphosis to a given variable Z.
%
% INPUT:
%   - Z: A matrix where the last column is the variable to transform.
% OUTPUT:
%   - Z_star: Transformed variable.
%
function Z_star = GA(Z)
    % Apply Gaussian anamorphosis transformation
    [DEDN, ~, ~] = GA_KDCE(Z, 'Triw', 20000, 0);
    Z_star = DEDN(:,3); % Extract transformed values
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Case 2: Multivariate Gaussian Anamorphosis
% -------------------------------------------
% This function compares the correlation coefficient of two variables
% before and after applying Gaussian Anamorphosis.
%
% INPUT:
%   - Z1: First variable (including X, Y coordinates)
%   - Z2: Second variable (including X, Y coordinates)
% OUTPUT:
%   - rho_before: Correlation before transformation
%   - rho_after: Correlation after transformation
%
function [rho_before, rho_after] = compare_rho(Z1, Z2)
    % Compute correlation before transformation
    rho_before = corr(Z1, Z2);

    % Apply Gaussian Anamorphosis transformation
    Z1_star = GA(Z1);
    Z2_star = GA(Z2);

    % Compute correlation after transformation
    rho_after = corr(Z1_star, Z2_star);
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Example Usage:
% -------------------------------------------
% Define variables from the dataset to test correlation changes
Z1 = [X Y Alum];
Z2 = [X Y Zn];

% Compare correlation before and after Gaussian Anamorphosis
[rho_orig, rho_transformed] = compare_rho(Z1, Z2);

% Display results
fprintf('Correlation Before: %f\n', rho_orig);
fprintf('Correlation After: %f\n', rho_transformed);

