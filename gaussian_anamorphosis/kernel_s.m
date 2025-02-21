%% Function: Kernel_s - Computes the Kernel Function at a Given Distance
% This function evaluates various kernel functions at a given distance `r`.
% Kernel functions are commonly used in density estimation, spatial analysis,
% and signal processing. The function supports multiple kernel types,
% including sinc, Gaussian, Epanechnikov, and Matérn kernels.
%
% INPUTS:
%   - r: Distance value(s) where the kernel function is evaluated
%   - kernel: String specifying the kernel function type
%   - nu: Shape parameter (used only for Matérn kernel)
%
% OUTPUT:
%   - y: Computed kernel function values
%
% SUPPORTED KERNEL TYPES:
%   - 'Sinc'  : Sinc function (sin(r)/r)
%   - 'Cosi'  : Cosine function (cos(r))
%   - 'Tria'  : Triangular kernel
%   - 'Tric'  : Tricubic kernel
%   - 'Quad'  : Epanechnikov quadratic kernel
%   - 'Gaus'  : Gaussian kernel (exp(-r^2))
%   - 'Expo'  : Exponential kernel (exp(-|r|))
%   - 'Exps'  : Exponential kernel with scaling (exp(-|r|^0.7))
%   - 'Trie'  : Triangular envelope kernel
%   - 'Triw'  : Triweight kernel
%   - 'Biwe'  : Biweight kernel
%   - 'Sphe'  : Spherical kernel
%   - 'Cauc'  : Cauchy kernel (1 / (1 + r^2))
%   - 'Dira'  : Dirac delta approximation
%   - 'Unif'  : Uniform kernel
%   - 'Mate'  : Matérn kernel (requires shape parameter `nu`)
%
% USAGE EXAMPLE:
%   y = kernel_s(0.5, 'Gaus'); % Compute Gaussian kernel at r = 0.5
%
function y = kernel_s(r, kernel, nu)
    if strcmp(kernel, 'Sinc') % Sinc function kernel
        y = (1 * (r == 0) + sin(r) ./ (r + (r == 0)));
    elseif strcmp(kernel, 'Cosi') % Cosine function kerne
        y = cos(r);
    elseif strcmp(kernel, 'Tria') % Triangular kernel
        y = ((1 - abs(r)).^2) .* (abs(r) <= 1);
    elseif strcmp(kernel, 'Tric') % Triangular kernel
        y = ((1 - abs(r).^3).^3) .* (abs(r) <= 1);
    elseif strcmp(kernel, 'Quad') % Epanechnikov Quadratic kernel
        y = ((1 - r.^2)) .* (abs(r) <= 1);
    elseif strcmp(kernel, 'Gaus') % Gaussian kernel
        y = exp(-r.^2);
    elseif strcmp(kernel, 'Expo') % Exponential kernel
        y = exp(-abs(r));
    elseif strcmp(kernel, 'Exps') % Scaled Exponential kernel
        y = exp(-(abs(r)).^(0.7));
    elseif strcmp(kernel, 'Trie') % Triangular envelope kernel
        y = ((1 - abs(r))) .* (abs(r) <= 1);
    elseif strcmp(kernel, 'Triw') % Triweight kernel
        y = ((1 - abs(r).^2).^3) .* (abs(r) <= 1);
    elseif strcmp(kernel, 'Biwe') % Biweight kernel
        y = ((1 - abs(r).^2).^2) .* (abs(r) <= 1);
    elseif strcmp(kernel, 'Sphe') % Spherical kernel
        y = (1 - 1.5 * abs(r) + 0.5 * abs(r).^3) .* (abs(r) <= 1);
    elseif strcmp(kernel, 'Cauc') % Cauchy kernel
        y = (1 ./ (1 + r.^2));
    elseif strcmp(kernel, 'Dira') % Dirac delta approximation
        y = 1 .* (abs(r) == 0) + 0 .* (abs(r) ~= 0);
    elseif strcmp(kernel, 'Unif') % Uniform kernel
        y = (r <= 1);
    elseif strcmp(kernel, 'Mate') % Matérn kernel (requires shape parameter `nu`)
        c0 = (2^(nu - 1)) * gamma(nu);
        j = r == 0;
        r(j) = eps; % Avoid division by zero
        bes = besselk(nu, r);
        y = (1 ./ c0) .* (r.^nu) .* bes; % Modified Bessel function of the second kind
    else
        % Error handling for unrecognized kernel
         error('Unrecognizable Kernel: Choose a valid kernel type.');
    end
end

