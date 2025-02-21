%% Function: KernBW_CVAL - Kernel-Based CDF Approximation
% This function computes:
%   1. The **step function CDF** (empirical cumulative distribution function).
%   2. The **kernel-based CDF approximation** using different kernel functions.
%
% The function uses the kernel integration function `kernel_i` to approximate
% the cumulative distribution function (CDF) with a given bandwidth.
%
% INPUTS:
%   - TS: Input dataset (vector of observed values)
%   - Tp: Points at which the CDF is evaluated
%   - Kernelt: Kernel function type (string, e.g., 'Triw', 'Quad', etc.)
%   - Bandw: Bandwidth parameter (h) for kernel smoothing
%   - fig_Flag: Plot flag (1 to generate plots, 0 to suppress)
%
% OUTPUTS:
%   - StpFun: Step function (empirical CDF)
%   - CDF_Kern: Kernel-based CDF approximation
%
% USAGE EXAMPLE:
%   [step_cdf, kernel_cdf] = KernBW_CVAL(TS, Tp, 'Triw', 0.1, 1);
%
function [StpFun, CDF_Kern] = KernBW_CVAL(TS, Tp, Kernelt, Bandw, fig_Flag)
    Z = TS; h = Bandw; % Bandwidth parameter
    NT = length(Tp); % Number of points for CDF evaluation
    x = sort(Tp); % Sorted evaluation points
    Za = sort(TS); % Sorted dataset
    N = length(Za); % Number of data points

    %% Compute Step Function CDF (Empirical CDF)
    % This is the non-parametric cumulative distribution function
    B = zeros(NT, 1);
    for i = 1:NT
        B(i) = sum(Z <= x(i)) / N; % Compute empirical probability at each point
    end

    % Plot Step CDF if fig_Flag is enabled
    if fig_Flag ~= 0
        figure;
        plot(x, B, '-', 'LineWidth', 1.5);
        hold on;
        xlabel('Z');
        ylabel('Cumulative Probability');
        set(gca, 'FontSize', 14);
        legend('Step CDF', 'Location', 'southeast');
    end

    %% Compute Kernel-Based CDF Approximation
    % This section approximates the CDF using kernel integration
    B2 = zeros(NT, 1);
    for i = 1:NT
        Zsum = 0;
        for j = 1:N
            a = Za(j);
            % Compute the integral of the kernel function
            if x(i) < a - h
                ZZ = 0; % If the point is far left, contribution is zero
            elseif x(i) > a + h
                ZZ = kernel_i(a + h, a, h, Kernelt) - kernel_i(a - h, a, h, Kernelt);
            else
                ZZ = kernel_i(x(i), a, h, Kernelt) - kernel_i(a - h, a, h, Kernelt);
            end
            Zsum = Zsum + ZZ;
        end
        % Compute final kernel CDF estimate
        B2(i) = sum(Zsum / (N * h));
    end

    % Plot Kernel-Based CDF if fig_Flag is enabled
    if fig_Flag ~= 0
        plot(x, B2, 'r');
        ylim([0 1.01]);
        legend('Step CDF', strcat(Kernelt, ' Kernel, h=', num2str(h)), 'Location', 'southeast');
    end

    % Return results
    CDF_Kern = B2; % Kernel-based CDF approximation
    StpFun = B; % Step function (empirical CDF)
end

