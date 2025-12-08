function [ h ] = RoT(TS)
%Silvermann's Rule of Thumb. h=1.06*A/(n^1/5). A=min(std(data),IQR/1.34) 
%Input:
% TS: Timeseries data
%
%Output: 
% h: suggested bandwidth

A=min([std(TS), iqr(TS)/1.34]);
n=length(TS);

h=1.06*A/(n^1/5);

end

