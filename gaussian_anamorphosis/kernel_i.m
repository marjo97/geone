%% Function: Kernel_i - Integral of Kernel Function
% This function computes the integral of a given kernel function for kernel
% density estimation (KDE) or smoothing applications. The function supports
% multiple kernel types and provides the corresponding analytical integral.
%
% INPUTS:
%   - x: Vector (or matrix) of distances
%   - a: Reference parameter (usually a shift or center)
%   - h: Bandwidth parameter (smoothing parameter)
%   - kernel: String specifying the kernel function type
%
% OUTPUT:
%   - y: Integral values of the selected kernel function
%
% Supported Kernel Types:
%   - 'Quad'  - Epanechnikov Quadratic Kernel
%   - 'Expo'  - Exponential Kernel
%   - 'Triw'  - Triweight Kernel
%   - 'Unif'  - Uniform Kernel
%   - 'Tric'  - Tricubic Kernel
%   - 'Tria'  - Bitriangular Kernel
%   - 'Sphe'  - Spherical Kernel
%   - 'Gaus'  - Gaussian Kernel (via error function `erf`)
%
% USAGE EXAMPLE:
%   y = kernel_i(x, a, h, 'Triw'); % Compute the integral for the Triweight kernel
%
function y = kernel_i(x, a, h, kernel)
    % Integration constant (can be adjusted if needed)
    C = 0;

    % Compute integral based on the selected kernel function
    if strcmp(kernel, 'Expo') % Exponential Kernel
        y = h * (x - a) .* (1 - exp(-abs(x - a) / h)) ./ abs(x - a) / 2 + C;
    elseif strcmp(kernel, 'Gaus') % Gaussian Kernel
        y = h / 2 * erf((x - a) / h) + C;
    elseif strcmp(kernel, 'Unif') % Uniform Kernel
        y = (x + C) / 2;
    elseif strcmp(kernel, 'Quad') % Epanechnikov Quadratic Kernel
        y = (x - a) - (x - a).^3 / (3 * h^2) + C;
        y = y * 3 / 4;
    elseif strcmp(kernel, 'Triw') % Triweight Kernel
        y = (x - a) - (x - a).^7 / (7 * h^6) + (3 * (x - a).^5) / (5 * h^4) - (x - a).^3 / h^2 + C;
        y = 35 * y / 32;
    elseif strcmp(kernel, 'Tric') % Tricubic Kernel
        y = -((x - a).^9 .* abs(x - a)) / (10 * h^9) - (3 * (x - a).^3 .* abs(x - a)) / (4 * h^3) + (3 * (x - a).^7) / (7 * h^6) + (x - a) + C;
        y = y / 1.1571;
    elseif strcmp(kernel, 'Tria') % Bitriangular Kernel
        y = -((x - a) .* (3 * h * abs(x - a) - x.^2 + 2 * a * x - 3 * h^2 - a^2)) / (3 * h^2);
        y = y * 3 / 2;
    elseif strcmp(kernel, 'Sphe') % Spherical Kernel
        y = ((x - a) .* ((x - a).^2 - 6 * h^2) .* abs(x - a)) / (8 * h^3) + (x - a);
        y = y * 4 / 3;
    else
        % Handle invalid kernel selection
        error('Unrecognizable Kernel: Choose a valid kernel type.');
    end
end
