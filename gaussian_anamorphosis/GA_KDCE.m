%% Function: GA_KDCE - Gaussian Anamorphosis via Kernel Density Cumulative Estimation (KDCE)
% This function performs **Gaussian Anamorphosis** using Kernel Density Cumulative
% Estimation (KDCE). It transforms a dataset to follow a Gaussian distribution
% using kernel smoothing and empirical cumulative distribution function (CDF) estimation.
%
% INPUTS:
%   - DED: Input dataset (matrix with at least three columns: X, Y, and a variable to transform)
%   - Kernelt: Kernel function type (default: 'Triw' - Triweight kernel)
%   - n: Number of interpolation points for the lookup table (default: 20000)
%   - flag: Plot flag (1 to enable plots, 0 to suppress; default: 0)
%
% OUTPUTS:
%   - DEDN: Transformed dataset with Gaussian anamorphosis applied
%   - LUT: Lookup table (LUT) containing:
%       * Original data points (Tp)
%       * Corresponding Gaussian values (z2)
%       * Cumulative distribution values (CDF_Kern)
%   - h: Estimated bandwidth for kernel smoothing
%
% USAGE EXAMPLE:
%   [DEDN, LUT, h] = GA_KDCE(DED, 'Triw', 20000, 0);
%
function [DEDN, LUT, h] = GA_KDCE(DED, Kernelt, n, flag)
    % Set default values if arguments are not provided
    if nargin < 2, Kernelt = 'Triw'; end
    if nargin < 3, n = 20000; end
    if nargin < 4, flag = 0; end

    % Extract third column (variable to be transformed)
    TS = DED(:,3);

    %% Step 1: Compute Kernel Density Estimate and Bandwidth Selection
    % `kde` estimates the density and cumulative distribution of the data
    [h, density, xmesh, cdf] = kde(TS, 2^14, min(TS), max(TS) * 1.07);

    %% Step 2: Generate Lookup Table (LUT) for Transformation
    % Define interpolation points from the minimum to maximum of TS
    Tp = linspace(min(TS) - h + h / 10000, max(TS) + h, n)'; % Ensure column vector
    [StpFun, CDF_Kern] = KernBW_CVAL(TS, Tp, Kernelt, h, flag); % Use column vector

    % Compute empirical CDF using the selected kernel
    CDF_Kern = CDF_Kern(:); % Ensure column vector

    % Apply inverse normal CDF to transform CDF_Kern into Gaussian values
    z2 = icdf('normal', CDF_Kern, 0, 1);

    % Construct Lookup Table (LUT): Original data points, Gaussian-transformed values, CDF
    LUT = [Tp, z2, CDF_Kern]; % Ensure LUT columns align correctly

    %% Step 3: Apply Transformation to Original Data
    % Compute transformed values for the original dataset
    [~, CDF_Kern_or] = KernBW_CVAL(TS, TS, Kernelt, h, 0);

    % Ensure CDF_Kern_or is a column vector
    CDF_Kern_or = CDF_Kern_or(:); % Ensure column vector

    % Apply inverse normal CDF to the original dataset
    z = icdf('normal', CDF_Kern_or, 0, 1);

    % Sort dataset by original values (TS) for consistency
    [~, I] = sort(TS);

    % Construct transformed dataset with Gaussian anamorphosis applied
    DEDN = [DED(I,1:2), z, TS(I)];
end
