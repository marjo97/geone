% This program displays Kriging maps like those made by the OrdKrig function.
%
% [Apo]=Krigrids( Xk, Yk, EKT, SF );
% INPUT: 
% Xk, Yk: The coordinates for the grid points
% VAL: The estimated values at the prediction points (fluctuation or random
%   field value)
% SF: The kriging standard deviation at the prediction points (not
%   required)
%
% OUTPUT:
% Apo: The volume of the deposit in the same units as Xk and Yk
%
% NOTE: The program keeps nan prediction values (not enough neighbors for
%   prediction)
%
%
% Created by Andy Pavlides, November 2016 for the Geostatistics Course of
% University of Liege


function Apo = Krigrids( Xk, Yk, VAL, SF )

%% Figure of Predictions

fig=figure;

axes1 = axes('Parent',fig,'DataAspectRatio',[1 1 1],'fontsize',14);
 xlim(axes1,[min(Xk)-0.3 max(Xk)+0.3]);
 ylim(axes1,[min(Yk)-0.2 max(Yk)+0.2]);
grid(axes1,'on');
hold(axes1,'all');
surf(Xk,Yk,VAL)
shading flat
colorbar
colormap('jet')
xlabel('West-East')
ylabel('South-North')
hold on
hold off
view(2)

%% Figure of Kriging error

if nargin>3
fig=figure;

axes1 = axes('Parent',fig,'DataAspectRatio',[1 1 1],'fontsize',14);
 xlim(axes1,[min(Xk)-0.3 max(Xk)+0.3]);
 ylim(axes1,[min(Yk)-0.2 max(Yk)+0.2]);
grid(axes1,'on');
hold(axes1,'all');
surf(Xk,Yk,SF)
shading flat
colorbar
colormap('bone')
xlabel('West-East')
ylabel('South-North')
title('Kriging error standard deviation')
hold on
hold off
view(2)
end

%% Sum of the Prediction

CellX=Xk(2)-Xk(1); CellY=Yk(2)-Yk(1); 
ArCell=CellX*CellY;

Apo=ArCell*nansum(nansum(VAL));
end








