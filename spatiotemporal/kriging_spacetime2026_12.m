%% ============================================================
%   Load Data
% =============================================================
% Spatial–temporal dataset
load('DEDT.mat');
load('DEDT_Tot.mat','DEDT');

%% ============================================================
%   Empirical Variogram (pre-computed)
% =============================================================
% Settings
Nc      = 15;
NcT     = 11;
Nugesti = 1;
MDIS    = 0.35;
TDIS    = 1;

% Empirical variogram (precomputed)
load EMPVAR.mat    % gives: Vario, tclcent, dclcent, PPC, ...

% Unique values of time-lags and distance-lags
t_un = unique(tclcent);
d_un = unique(dclcent);

%% ============================================================
%   Plot: Variogram vs Distance for selected times
% =============================================================
% Indices for chosen time-slices
t_inde(:,1) = find(tclcent == t_un(1));
t_inde(:,2) = find(tclcent == t_un(7));
t_inde(:,3) = find(tclcent == t_un(9));
t_inde(:,4) = find(tclcent == t_un(11));

titlesD = { ...
    't = 0', ...
    't = 40 mins (6 slides)', ...
    't = 53 mins (8 slides)', ...
    't = 67 mins (10 slides)'};

figure(2);
for i = 1:4
    subplot(2,2,i);
    plot(dclcent(t_inde(:,i)), Vario(t_inde(:,i)), 'x');
    hold on;
    plot(dclcent(t_inde(:,i)), Vario(t_inde(:,i)), 'r:');
    ylim([0 max(Vario)]);
    xlabel('Distance (\mum)');
    ylabel('Variogram');
    title(titlesD{i});
end
set(gcf,'Position',[70 70 700 500]);
sgtitle('Distance slices at fixed times');

%% ============================================================
%   Plot: Variogram vs Time for selected distances
% =============================================================
d_inde(:,1) = find(dclcent == d_un(1));
d_inde(:,2) = find(dclcent == d_un(9));
d_inde(:,3) = find(dclcent == d_un(12));
d_inde(:,4) = find(dclcent == d_un(14));

titlesT = { ...
    'd = 0', ...
    'd = 1.56 \mum', ...
    'd = 2.15 \mum', ...
    'd = 2.54 \mum'};

figure(3);
for i = 1:4
    subplot(2,2,i);
    plot(tclcent(d_inde(:,i)) * 12, Vario(d_inde(:,i)), 'x');
    hold on;
    plot(tclcent(d_inde(:,i)) * 12, Vario(d_inde(:,i)), 'r:');
    ylim([0 max(Vario)]);
    xlabel('Time (min)');
    ylabel('Variogram');
    title(titlesT{i});
end
set(gcf,'Position',[70 70 700 500]);
sgtitle('Time slices at fixed distances');

%% ============================================================
%   3D Variogram Cloud
% =============================================================
figure(1);
plot3(tclcent*12, dclcent, Vario, '*');
xlabel('Time (min)');
ylabel('Distance (\mum)');
zlabel('Variogram');
title('3D Variogram Cloud');

%% ============================================================
%   Save Figures (cropped)
% =============================================================
saveDir  = 'D:\used\MatlabFigs';
tempPath = 'D:\MatlabDat\Figures\temp';

names = {'3Dvario','Dis_at_T','T_at_dis'};

for i = 1:3
    print(i, tempPath,'-dpng');
    img  = imread([tempPath '.png']);
    img2 = crop_img(img, 5);
    imwrite(img2, fullfile(saveDir, ['Fig' names{i} '.png']));
end

%% ============================================================
%   Variogram Model Fitting (HCE)
% =============================================================
tic;
[Param, ERR, lags, lagt, varioz, lagsn, lagtn, variom] = ...
    VarHCEt(DEDT, Nc, NcT, Nugesti, MDIS, TDIS, 1);

save Temp Param;
savefig('Variogr.fig');
toc;

%% ============================================================
%   Space–Time Kriging
% =============================================================
close all;

load Grid2;               % contains Xp, Yp
Tp = max(DEDT(:,3));      % final time

% Remove early-time data
DEDT2 = DEDT;
mask = (DEDT(:,3) < 4.4) | (DEDT(:,3) == max(DEDT(:,3)));
DEDT2(mask,:) = [];

% Fitted variogram parameters
Param = [0.12873 0.52673 0.91224 0.21602 0.012608 0.0019158];

maxdis   = 0.3;
maxtdis  = 0.5;
minneigh = 3;

[EKT, Xk, Yk, SF, PLG] = OrdKrigT(Xp, Yp, Tp, DEDT2, ...
                                  Param, maxdis, maxtdis, minneigh);

% Plot kriging estimate
figure(1); colormap('parula');
Krigrids(Xk, Yk, EKT);
title('Kriging Estimate');

%% ============================================================
%   Real Data (for comparison)
% =============================================================
load('DEDT_Tot.mat','DEDT_tot');
TEST = reshape(DEDT_tot{12}(:,3),512,512)';
TEST(1:2:end,:) = [];
TEST(:,1:2:end) = [];

figure(2); colormap('parula');
Krigrids(Xk, Yk, TEST);
title('Measured');

figure(3); colormap('parula');
Krigrids(Xk, Yk, (EKT - TEST));
title('Difference');

% Apply same color scale
figure(1); caxis([-1.7 1.5]);
figure(2); caxis([-1.7 1.5]);

%% ============================================================
%   Save Figures (cropped)
% =============================================================
names = {'Krig_Pred','Measured','DiFF'};
for i = 1:3
    print(i, tempPath,'-dpng');
    img  = imread([tempPath '.png']);
    img2 = crop_img(img,5);
    imwrite(img2, fullfile(saveDir, ['Fig' names{i} '.png']));
end

%% ============================================================
%   Accuracy Metrics
% =============================================================
AA   = EKT - TEST;
RMSE = sqrt(mean(AA(:).^2));
Rho  = corr(EKT(:), TEST(:));

% ===============================================================
%  Spatio–Temporal Empirical Semivariogram
% ===============================================================
%
%  Computes an empirical ST semivariogram γ(h,τ) for space–time data.
%
%  INPUTS
%  ---------------------------------------------------------------
%   Lagt   : number of temporal lag classes
%   Lagd   : number of spatial  lag classes
%   DATA   : N×4 matrix:  [X  Y  T  VALUE]
%   Fiflag : (optional) =1 plot results, =0 no plots
%   MDIS   : (optional) spatial   cutoff multiplier (0–1)
%   TDIS   : (optional) temporal  cutoff multiplier (0–1)
%
%  OUTPUTS
%  ---------------------------------------------------------------
%   Vario    : vector of empirical variogram values γ(h,τ)
%   tclcent  : temporal lag class centers
%   dclcent  : spatial  lag class centers
%   PPC      : number of pairs in each (h,τ) class
%
% ===============================================================
function [Vario, tclcent, dclcent, PPC] = EmpeirvarST(Lagt, Lagd, DATA, Fiflag, MDIS, TDIS)

%% ---------------------------------------------------------------
%  Default parameters
% ---------------------------------------------------------------
if nargin < 6, TDIS   = 0.5; end
if nargin < 5, MDIS   = 0.5; end
if nargin < 4, Fiflag = 1;   end

%% ---------------------------------------------------------------
%  Extract variables from data matrix
% ---------------------------------------------------------------
X   = DATA(:,1);
Y   = DATA(:,2);
T   = DATA(:,3);
VAL = DATA(:,4);

%% ---------------------------------------------------------------
%  Compute all pairwise distances
% ---------------------------------------------------------------
tist = pdist2(T,T);        % temporal distances
dis  = pdist2([X Y],[X Y]);% spatial distances

% Maximum distances used for binning (cutoffs)
MTDIS  = max(tist(:)) * TDIS; % time cutoff
MSpDIS = max(dis(:))  * MDIS; % space cutoff

% Bin widths
tbin = MTDIS  / Lagt;
dbin = MSpDIS / Lagd;

% Assign each pair to a temporal/spatial class
Tclass = round(tist / tbin);
Dclass = round(dis  / dbin);

% Class centers (h and τ)
tclcenter = (0:Lagt) * tbin;
dclcenter = (0:Lagd) * dbin;

%% ---------------------------------------------------------------
%  Compute empirical semivariogram for each (h,τ) class
% ---------------------------------------------------------------
Vario = zeros(Lagt+1, Lagd+1);
PPC   = zeros(Lagt+1, Lagd+1);
TT    = zeros(Lagt+1, Lagd+1);
DD    = zeros(Lagt+1, Lagd+1);

for i = 0:Lagt
    for j = 0:Lagd

        % Index of all pairs in class (i,j)
        [idx1, idx2] = find(Tclass == i & Dclass == j);

        % Number of point pairs
        PPC(i+1,j+1) = length(idx1);

        if PPC(i+1,j+1) > 0
            % Semivariance γ = 0.5 * mean[(z(x)-z(x+h))^2]
            Vario(i+1,j+1) = 0.5 * mean((VAL(idx1) - VAL(idx2)).^2);
        else
            Vario(i+1,j+1) = NaN;
        end

        % Store class-centers
        TT(i+1,j+1) = tclcenter(i+1);
        DD(i+1,j+1) = dclcenter(j+1);
    end
end

%% ---------------------------------------------------------------
%  Reshape to vectors
% ---------------------------------------------------------------
Vario   = Vario(:);
tclcent = TT(:);
dclcent = DD(:);

%% ---------------------------------------------------------------
%  Optional visualization
% ---------------------------------------------------------------
if Fiflag ~= 0
    figure(1);
    plot3(tclcent, dclcent, Vario, '*');
    xlabel('Temporal lag (\tau)');
    ylabel('Spatial lag (h)');
    zlabel('Semivariogram \gamma(h,\tau)');
    title('Empirical Spatio–Temporal Variogram');
end

end

% ===============================================================
%  VarHCEt.m
%  -----------------------------------------------
%  Estimates the HCE spatio–temporal variogram model
%  using (weighted) least squares.
%
%  [Param, ERR, lags, lagt, varioz, lagsn, lagtn, variom] = ...
%       VarHCEt(data, Nc, NcT, Nugesti, MDIS, TDIS, flag)
%
%  INPUT
%  ---------------------------------------------------------------
%   data    : [X  Y  T  FLUCTUATION]  (N×4 matrix)
%   Nc      : Number of spatial lag classes
%   NcT     : Number of temporal lag classes
%   Nugesti : (currently not used – kept for compatibility)
%   MDIS    : Spatial cutoff factor (0–1) relative to max pair distance
%             MDIS = 0.5 → max spatial lag = 0.5 * max(spatial distance)
%             (Default = 0.5)
%   TDIS    : Temporal cutoff factor (0–1) relative to max time difference
%             (Default = 0.5)
%   flag    : =1 → show variogram fit figure
%             =0 → no figure (Default = 1)
%
%  OUTPUT
%  ---------------------------------------------------------------
%   Param   : [ s^2, b, tc, xi, a, nugget ] (HCE model parameters)
%   ERR     : Sum of squared error between model and empirical variogram
%   lags    : Spatial lag centers (empirical)
%   lagt    : Temporal lag centers (empirical)
%   varioz  : Empirical variogram values at (lags, lagt)
%   lagsn   : Spatial lag grid (model)
%   lagtn   : Temporal lag grid (model)
%   variom  : Modeled variogram values on (lagsn, lagtn)
%
%  NOTE:
%   This function assumes an HCE covariance model implemented in HCEt.m:
%       C(h,t) = HCEt(Param, t, h)
%   and uses γ(h,t) = C(0,0) - C(h,t).
%
% ===============================================================
function [Param, ERR, lags, lagt, varioz, lagsn, lagtn, variom] = ...
         VarHCEt(data, Nc, NcT, Nugesti, MDIS, TDIS, flag)

%% ---------------------------------------------------------------
%  Input handling & defaults
% ---------------------------------------------------------------
if nargin < 5 || isempty(MDIS)
    MDIS = 0.5;
end

if nargin < 6 || isempty(TDIS)
    TDIS = 0.5;
end

% Clip MDIS to [0,1]
MDIS = min(max(MDIS,0),1);

if nargin < 7 || isempty(flag)
    flag = 1;   % show plots by default
end

% Nugesti is currently not used explicitly
nugesti = 0; %#ok<NASGU>  % kept only for interface compatibility

%% ---------------------------------------------------------------
%  Load data columns
% ---------------------------------------------------------------
x  = data(:,1);
y  = data(:,2);
t  = data(:,3);
rf = data(:,4);

%% ---------------------------------------------------------------
%  Normalize characteristic distances (for initial guesses)
% ---------------------------------------------------------------
SPDI = sqrt((max(x) - min(x)).^2 + (max(y) - min(y)).^2);  % spatial extent
TIDI = max(t) - min(t);                                   % temporal extent

%% ---------------------------------------------------------------
%  Initial guess and bounds for HCE parameters
%  [ s^2,      b,        tc,        xi,    a,       nugget ]
% ---------------------------------------------------------------
beta0 = [ 10,           SPDI/8,   TIDI/4,  0.02,  eps,   var(rf)/10 ];
LB    = [ eps,          SPDI/50,  TIDI/25, 0.01,  eps,   eps        ];
UB    = [ inf,          SPDI*3,   TIDI*2,  0.3,   6.0,   var(rf)    ];

%% ---------------------------------------------------------------
%  Objective function: least squares between empirical & model γ(h,t)
% ---------------------------------------------------------------
objectiveFun = @(beta, vario_emp, tcent, dcent) ...
    sum( ...
        ( vario_emp - ...
          ( HCEt(beta, 0, 0) - HCEt(beta, tcent, dcent) ) ...
        ).^2 ...
    );

%% ---------------------------------------------------------------
%  Empirical spatio–temporal variogram
% ---------------------------------------------------------------
% EmpeirvarST(Lagt, Lagd, DATA, Fiflag, MDIS, TDIS)
[varioz, tclcenter, dclcenter, npairs] = ...
    EmpeirvarST(NcT, Nc, [x y t rf], 0, MDIS, TDIS); %#ok<ASGLU>

% Empirical lag centers
lags = dclcenter;
lagt = tclcenter;

%% ---------------------------------------------------------------
%  Fit model via constrained optimization (fmincon)
% ---------------------------------------------------------------
options = optimset('display','final', ...
                   'TolX',1e-5, 'TolFun',1e-4, ...
                   'MaxFunEvals',1e5, 'MaxIter',1e5);

Param = fmincon(@(beta) objectiveFun(beta, varioz, tclcenter, dclcenter), ...
                beta0, [], [], [], [], LB, UB, [], options);

%% ---------------------------------------------------------------
%  Build model variogram on a smooth lag grid
% ---------------------------------------------------------------
lagsn = linspace(eps, max(lags), 100);   % spatial lags (model grid)
lagtn = linspace(eps, max(lagt), 60);    % temporal lags (model grid)

[Tgrid, Dgrid] = meshgrid(lagtn, lagsn);

% γ(h,t) = C(0,0) - C(h,t)
variom    = HCEt(Param, 0, 0) - HCEt(Param, Tgrid, Dgrid);
variom_lc = HCEt(Param, 0, 0) - HCEt(Param, lagt, lags);

% Sum of squared errors between empirical and model at empirical lags
ERR = sum((variom_lc - varioz).^2);

%% ---------------------------------------------------------------
%  Optional plotting
% ---------------------------------------------------------------
if flag ~= 0
    figure;
    plot3(lagt, lags, varioz, 'bo', 'MarkerFaceColor', 'b');
    hold on;

    hSurf = mesh(Tgrid, Dgrid, variom);
    hSurf.FaceAlpha = 0.6;
    hSurf.EdgeAlpha = 0.4;
    hSurf.LineWidth = 1.2;

    view(65, 25);
    set(gca, 'FontSize', 14);
    title('Spatio–Temporal Variogram: Empirical vs HCE Model');
    xlabel('Time lag');
    ylabel('Spatial lag');
    zlabel('\gamma(h,t)');

    lgd = legend('Empirical','Model');
    lgd.Location = 'best';
    hold off;
end

end

% ========================================================================
%  Ordinary Spatio–Temporal Kriging using HCE covariance model
% ========================================================================
%
%  [EKT, Xk, Yk, SF, PLG] = OrdKrigT(Xp, Yp, Tp, DATA, Param, ...
%                                   maxdis, maxtdis, minneigh)
%
%  INPUT
%  ------------------------------------------------------------------------
%   Xp, Yp   : Coordinates of prediction grid
%   Tp       : Time coordinates of prediction grid
%   DATA     : [X Y T VALUE]
%   Param    : HCE variogram parameters
%
%   maxdis   : spatial search radius multiplier (default 0.5)
%   maxtdis  : temporal search radius multiplier
%   minneigh : minimum number of neighbors required (default 3)
%
%  OUTPUT
%  ------------------------------------------------------------------------
%   EKT  : Estimated kriged values on grid
%   Xk,Yk: Unique X and Y coordinates of prediction grid
%   SF   : Kriging standard deviation
%   PLG  : Number of neighbors per prediction
%
% ========================================================================
function [EKT, Xk, Yk, SF, PLG] = OrdKrigT(Xp, Yp, Tp, DATA, Param, maxdis, maxtdis, minneigh)

%% ------------------------------------------------------------------------
%   Defaults
% -------------------------------------------------------------------------
if nargin < 6 || isempty(maxdis),   maxdis   = 0.5; end
if nargin < 7 || isempty(maxtdis),  maxtdis  = 0.5; end
if nargin < 8 || isempty(minneigh), minneigh = 3;   end

% Minimum distance tolerance (avoid division by zero)
mindis = 1000 * eps;

%% ------------------------------------------------------------------------
%   Extract data
% -------------------------------------------------------------------------
X  = DATA(:,1);
Y  = DATA(:,2);
T  = DATA(:,3);
V  = DATA(:,4);
n  = length(X);

%% ------------------------------------------------------------------------
%   Convert search radii to meaningful units
% -------------------------------------------------------------------------
Dspace = pdist2(DATA(:,1:2), DATA(:,1:2));
Dtime  = pdist2(DATA(:,3), DATA(:,3));

% Spatial search radius based on parameter scaling
maxdis  = maxdis  * 2.5 * Param(2) / Param(3);
maxtdis = maxtdis * max(Dtime(:));

% Spatial max-distance constraints
if maxdis > 0.33 * max(Dspace(:))
    maxdis = 0.33 * max(Dspace(:));
end

if maxtdis == 0
    maxtdis = inf;
end

clear Dspace Dtime;

%% ------------------------------------------------------------------------
%   Prediction grid coordinates
% -------------------------------------------------------------------------
Xk = unique(Xp);
Yk = unique(Yp);
Tk = unique(Tp);

nx = length(Xk);
ny = length(Yk);
nt = length(Tk);

%% ------------------------------------------------------------------------
%   Precompute data covariance matrix C_{XX}
% -------------------------------------------------------------------------
d_all = pdist2([X Y], [X Y]);
t_all = pdist2(T, T);

C_data = HCEt(Param, t_all, d_all);   % full covariance matrix

%% ------------------------------------------------------------------------
%   Initialize outputs
% -------------------------------------------------------------------------
EKT = nan(ny, nx, nt);   % kriging estimates
SF  = nan(ny, nx, nt);   % kriging std errors
PLG = zeros(ny, nx, nt); % number of neighbors

%% ------------------------------------------------------------------------
%   Loop through grid points
% -------------------------------------------------------------------------
counter = 0;

for iy = 1:ny
    for ix = 1:nx
        for it = 1:nt

            counter = counter + 1;
            if mod(counter, 1500) == 0
                disp(counter);
            end

            % Target point
            x0 = Xk(ix);
            y0 = Yk(iy);
            t0 = Tk(it);

            % Distance to all data
            dist_spatial = sqrt((X - x0).^2 + (Y - y0).^2);
            dist_temporal = abs(T - t0);

            % Find neighbors
            idx = find(dist_spatial < maxdis & dist_temporal < maxtdis);

            PLG(iy, ix, it) = length(idx);

            if length(idx) < minneigh
                continue;   % not enough neighbors → skip prediction
            end

            % Extract neighbor locations/values
            Xn = X(idx); 
            Yn = Y(idx); 
            Tn = T(idx); 
            Vn = V(idx);

            sgt = length(idx);

            %% -------------------------------------------------------------
            %   Build covariance matrix C (neighbor–neighbor)
            % -------------------------------------------------------------
            Cx = zeros(sgt+1);
            D_local  = pdist2([Xn Yn], [Xn Yn]);
            T_local  = pdist2(Tn, Tn);
            Cx(1:sgt,1:sgt) = HCEt(Param, T_local, D_local);

            % Ordinary kriging constraint (lambda sum = 1)
            Cx(sgt+1,:) = 1;
            Cx(:,sgt+1) = 1;
            Cx(sgt+1,sgt+1) = 0;

            %% -------------------------------------------------------------
            %   Build cross-covariance vector C_u (neighbor–target)
            % -------------------------------------------------------------
            d_vec = pdist2([x0 y0], [Xn Yn]);
            t_vec = pdist2(t0, Tn);
            Cu = zeros(sgt+1,1);
            Cu(1:sgt) = HCEt(Param, t_vec, d_vec);
            Cu(sgt+1) = 1;

            %% -------------------------------------------------------------
            %   Solve for weights (Cx * L = Cu)
            % -------------------------------------------------------------
            L = Cx \ Cu;

            %% -------------------------------------------------------------
            %   Kriging estimate and variance
            % -------------------------------------------------------------
            EKT(iy,ix,it) = Vn' * L(1:sgt);

            % Kriging variance:
            % σ^2 = C(0,0) - L' * Cu  + nugget
            C00 = HCEt(Param, eps, eps);
            SF(iy,ix,it) = sqrt( C00 - L(1:sgt)' * Cu(1:sgt) - L(sgt+1) + Param(6) );

        end
    end
end

end

% =========================================================================
%  Krigrids.m
%  -------------------------------------------------------------------------
%  Displays kriging prediction maps (and optionally error maps) in 2D.
%
%  Apo = Krigrids( Xk, Yk, VAL, SF )
%
%  INPUT
%   Xk, Yk : 1D vectors of grid coordinates (unique X and Y)
%   VAL   : 2D matrix of kriging estimates at grid locations
%   SF    : (optional) kriging standard deviation at grid locations
%
%  OUTPUT
%   Apo   : Total volume = sum(VAL * cell_area)
%
%  NOTES
%   - Keeps NaNs where kriging had insufficient neighbors.
%   - Creates two figures:
%         (1) Kriging prediction map
%         (2) Kriging error (if SF supplied)
%
% =========================================================================
function Apo = Krigrids(Xk, Yk, VAL, SF)

%% ------------------------------------------------------------------------
%   Figure 1 – Kriging prediction map
% -------------------------------------------------------------------------
fig = figure;
axes1 = axes('Parent', fig, ...
             'DataAspectRatio',[1 1 1], ...
             'FontSize',14);
hold(axes1, 'on');
grid(axes1, 'on');

surf(Xk, Yk, VAL, 'Parent', axes1);
shading flat;
colorbar;
colormap('jet');

xlabel('West–East');
ylabel('South–North');
title('Kriging Estimate');
view(2);    % top-view

hold(axes1, 'off');

%% ------------------------------------------------------------------------
%   Figure 2 – Kriging standard deviation (if provided)
% -------------------------------------------------------------------------
if nargin > 3 && ~isempty(SF)
    fig = figure;
    axes1 = axes('Parent', fig, ...
                 'DataAspectRatio',[1 1 1], ...
                 'FontSize',14);
    hold(axes1, 'on');
    grid(axes1, 'on');

    surf(Xk, Yk, SF, 'Parent', axes1);
    shading flat;
    colorbar;
    colormap('bone');

    xlabel('West–East');
    ylabel('South–North');
    title('Kriging Standard Deviation');

    view(2);
    hold(axes1, 'off');
end

%% ------------------------------------------------------------------------
%   Total volume calculation
% -------------------------------------------------------------------------
% Cell dimensions
CellX  = Xk(2) - Xk(1);
CellY  = Yk(2) - Yk(1);
ArCell = CellX * CellY;

% Sum ignoring NaNs
Apo = ArCell * nansum(VAL(:));

end