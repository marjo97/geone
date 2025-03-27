function [R_THETA] = ellip(a, b, th)
%   Computes the radial distance from the center of an ellipse at angle θ.
%
%   This function returns the distance from the center of an ellipse to its
%   boundary at a given angle θ (in radians), assuming the ellipse is centered
%   at the origin and aligned with the coordinate axes.
%
%   INPUTS:
%       a     : Semi-major axis length of the ellipse
%       b     : Semi-minor axis length of the ellipse
%       th    : Angle(s) in radians at which to compute the radial distance
%
%   OUTPUT:
%       R_THETA : Radial distance(s) from the center of the ellipse at angle(s) th
%
%   The formula used is derived from the polar equation of an ellipse:
%       R(θ) = (a * b) / sqrt((b * cos(θ))^2 + (a * sin(θ))^2)
%
%   EXAMPLE:
%       theta = linspace(0, 2*pi, 100);
%       r = ellip(5, 3, theta);
%       polarplot(theta, r);
%
    % Compute the radial distance from the center to the ellipse boundary at angle th
    R_THETA = (a * b) ./ sqrt((b .* cos(th)).^2 + (a .* sin(th)).^2);
end

