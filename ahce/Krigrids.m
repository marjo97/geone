function Apo = Krigrids(Xk, Yk, VAL, SF)
%KRIGRIDS - Display Kriging prediction maps and optionally error maps.
%
% This function visualizes the results of a kriging prediction, including
% the estimated values and, if provided, the kriging standard deviations.
% It also calculates the total volume represented by the kriged estimates.
%
% SYNTAX:
%   Apo = Krigrids(Xk, Yk, VAL)
%   Apo = Krigrids(Xk, Yk, VAL, SF)
%
% INPUTS:
%   Xk   - Grid coordinates in the X (East-West) direction (matrix)
%   Yk   - Grid coordinates in the Y (North-South) direction (matrix)
%   VAL  - Matrix of estimated kriging values at each grid point
%   SF   - (Optional) Kriging standard deviation matrix at each grid point
%
% OUTPUT:
%   Apo  - Estimated total volume under the kriging surface
%          (in same units as Xk and Yk)
%
% NOTES:
% - The function supports NaN values in VAL and does not interpolate them.
% - Surface plots are 2D shaded using `view(2)`.
% - The kriging error (SF) is only plotted if provided.
%
% Created by Andy Pavlides (2016), University of Liège
% Updated with documentation and comments

%% --------- Plot Kriging Predictions ---------
fig = figure;
axes1 = axes('Parent', fig, 'DataAspectRatio', [1 1 1], 'fontsize', 14);

% Set plot limits with buffer
xlim(axes1, [min(Xk(:)) - 0.3, max(Xk(:)) + 0.3]);
ylim(axes1, [min(Yk(:)) - 0.2, max(Yk(:)) + 0.2]);

% Plot kriging values
grid(axes1, 'on');
hold(axes1, 'on');
surf(Xk, Yk, VAL, 'EdgeColor', 'none');
shading flat;
colorbar;
colormap('jet');
xlabel('West-East');
ylabel('South-North');
title('Kriging Prediction');
view(2); % 2D top-down view
hold off;

%% --------- Plot Kriging Standard Deviation (Error) ---------
if nargin > 3 && ~isempty(SF)
    fig = figure;
    axes1 = axes('Parent', fig, 'DataAspectRatio', [1 1 1], 'fontsize', 14);

    xlim(axes1, [min(Xk(:)) - 0.3, max(Xk(:)) + 0.3]);
    ylim(axes1, [min(Yk(:)) - 0.2, max(Yk(:)) + 0.2]);

    grid(axes1, 'on');
    hold(axes1, 'on');
    surf(Xk, Yk, SF, 'EdgeColor', 'none');
    shading flat;
    colorbar;
    colormap('bone');
    xlabel('West-East');
    ylabel('South-North');
    title('Kriging Error Standard Deviation');
    view(2);
    hold off;
end

%% --------- Compute Approximate Total Volume ---------
% Cell area based on regular grid spacing
CellX = Xk(2) - Xk(1);
CellY = Yk(2) - Yk(1);
ArCell = CellX * CellY;

% Total volume = area per cell * sum of kriging values (ignoring NaNs)
Apo = ArCell * nansum(nansum(VAL));

end







