%% Function: KDE - Kernel Density Estimation
% This function computes the kernel density estimation (KDE) of a given dataset
% using the discrete cosine transform (DCT) approach. It estimates the probability
% density function (PDF) and optionally the cumulative density function (CDF).
%
% INPUTS:
%   - data: Input dataset (column vector)
%   - n: Number of mesh points (default: 2^14)
%   - MIN: Minimum value for the density range (optional)
%   - MAX: Maximum value for the density range (optional)
%
% OUTPUTS:
%   - bandwidth: Estimated bandwidth for KDE
%   - density: Probability density function (PDF) values
%   - xmesh: Mesh grid for density estimation
%   - cdf (optional): Cumulative density function values
%
function [bandwidth, density, xmesh, cdf] = kde(data, n, MIN, MAX)
    % Ensure data is a column vector
    data = data(:);

    % Set default number of mesh points (power of 2 for efficiency)
    if nargin < 2, n = 2^14; end
    n = 2^ceil(log2(n));

     % Set default range if MIN and MAX are not provided
    if nargin < 4
        minimum = min(data);
        maximum = max(data);
        Range = maximum - minimum;
        MIN = minimum - Range / 2;
        MAX = maximum + Range / 2;
    end

    % Define range and grid spacing
    R = MAX - MIN;
    dx = R / (n - 1);
    xmesh = MIN:dx:MAX;

    % Compute initial histogram-based density estimate
    initial_data = histc(data, xmesh) / length(unique(data));
    initial_data = initial_data / sum(initial_data);

    % Compute the discrete cosine transform (DCT)
    a = dct1d(initial_data);

    % Compute optimal bandwidth using the fixed-point method
    I = (1:n-1)'.^2;
    a2 = (a(2:end) / 2).^2;
    t_star = root(@(t) fixed_point(t, length(data), I, a2), length(data));

    % Compute density estimate using inverse DCT
    a_t = a .* exp(-[0:n-1]'.^2 * pi^2 * t_star / 2);

    % Ensure density values are non-negative
    density = idct1d(a_t) / R;
    bandwidth = sqrt(t_star) * R;
    density(density < 0) = eps;

    % Compute cumulative density function (CDF) if requested
    if nargout > 3
        f = 2 * pi^2 * sum(I .* a2 .* exp(-I * pi^2 * t_star));
        t_cdf = (sqrt(pi) * f * length(data))^(-2/3);
        a_cdf = a .* exp(-[0:n-1]'.^2 * pi^2 * t_cdf / 2);
        cdf = cumsum(idct1d(a_cdf)) * (dx / R);
    end
end

%% Function: Fixed Point Solver
% Implements the function t - zeta * gamma^[l](t) used in bandwidth selection.
%
% INPUTS:
%   - t: Bandwidth parameter to optimize
%   - N: Number of data points
%   - I: Squared index vector
%   - a2: Squared DCT coefficients
%
% OUTPUT:
%   - out: Fixed point equation result
%
function out = fixed_point(t, N, I, a2)
    l = 7; % Order for computation
    f = 2 * pi^(2 * l) * sum(I.^l .* a2 .* exp(-I * pi^2 * t));

    % Iterative refinement for fixed point
    for s = l-1:-1:2
        K0 = prod(1:2:2*s-1) / sqrt(2 * pi);
        const = (1 + (1/2)^(s + 1/2)) / 3;
        time = (2 * const * K0 / N / f)^(2 / (3 + 2 * s));
        f = 2 * pi^(2 * s) * sum(I.^s .* a2 .* exp(-I * pi^2 * time));
    end
    % Compute output for fixed point iteration
    out = t - (2 * N * sqrt(pi) * f)^(-2/5);
end

%% Function: dct1d - Discrete Cosine Transform
% Computes the discrete cosine transform (DCT) of the input column vector.
%
% INPUT:
%   - data: Input column vector
% OUTPUT:
%   - data: Transformed vector after DCT
%
function data = dct1d(data)
    [nrows, ~] = size(data);

    % Compute DCT weights
    weight = [1; 2 * (exp(-i * (1:nrows-1) * pi / (2 * nrows))).'];

    % Apply DCT transformation
    data = [data(1:2:end, :); data(end:-2:2, :)];
    data = real(weight .* fft(data));
end

%% Function: idct1d - Inverse Discrete Cosine Transform
% Computes the inverse discrete cosine transform (IDCT).
%
% INPUT:
%   - data: Input column vector (DCT-transformed)
% OUTPUT:
%   - out: Reconstructed data from IDCT
%
function out = idct1d(data)
    [nrows, ~] = size(data);

    % Compute IDCT weights
    weights = nrows * exp(i * (0:nrows-1) * pi / (2 * nrows)).';

    % Apply inverse FFT to retrieve original signal
    data = real(ifft(weights .* data));

    % Reconstruct signal in proper order
    out = zeros(nrows, 1);
    out(1:2:nrows) = data(1:nrows/2);
    out(2:2:nrows) = data(nrows:-1:nrows/2+1);
end

%% Function: Root Solver for Bandwidth Estimation
% Finds the smallest root for optimal bandwidth selection.
%
% INPUTS:
%   - f: Function handle for root-finding
%   - N: Number of data points
%
% OUTPUT:
%   - t: Optimal bandwidth parameter
%
function t = root(f, N)
    % Set search range for bandwidth estimation
    N = 50 * (N <= 50) + 1050 * (N >= 1050) + N * ((N < 1050) & (N > 50));
    tol = 10^-12 + 0.01 * (N - 50) / 1000;
    flag = 0;
    while flag == 0
        try
            % Try finding root within initial tolerance
            t = fzero(f, [0, tol]);
            flag = 1;
        catch
            % If root not found, increase search interval
            tol = min(tol * 2, .1);
        end
        % If all else fails, use alternative minimization method
        if tol == .1
            t = fminbnd(@(x) abs(f(x)), 0, .1);
            flag = 1;
        end
    end
end
