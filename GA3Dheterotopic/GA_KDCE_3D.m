function [DEDN,LUT, h] = GA_KDCE_3D(DED,Kernelt,n, flag)

%GA_KDCE Does Gaussian Anamorphosis using the KDCE and Normal Score
%Transform
%INPUT:
% DED: [X Y Z VAL] with Val being the non-Gaussian data vector.
% Kernelt: Kernel used for KDCE (Default Triweight)
% n: How many points the Look Up Table will have (default 20000)
% flag: Do we want figure? Default =0
%
%      *******  Kernel choices:         ******
%               Exponential:    'Expo'
%               Epanechnikov:   'Quad'
%               Triweight:      'Triw'
%               Uniform:        'Unif'
%               Tricubic:       'Tric'
%               Bitriangular:   'Tria'
%               Spherical:      'Sphe'
%
% 
% OUTPUT:
% DEDN: [X Y Ζ Normalized VAL] with Normalized being the normalized values
% Keep in mind that X Y Ζ VAL are NOT on the same order as DED. 
% LUT: Look Up Table: [Original, normalized, KCDE]
% h: Kernel Bandwidth
%
% EXAMPLE: 
% X= round(rand(100,1)*1000)/100; Y= round(rand(100,1)*1000)/100; Ζ= round(rand(100,1)*1000)/100;
% VAL = log(round(rand(100,1)*1000)/1000 + (round(rand(100,1)*3000)/1000).^2 +2);  
% [DEDN,LUT, h] = GA_KDCE([X Y Ζ VAL],'Quad',10000, 1);

TS=DED(:,4); 

if nargin<2
    Kernelt='Triw';
end
if nargin<3
    n=20000;
end
if nargin<4
    flag=0;
end

i_ts= ~isnan(TS);

TS_clean = TS(i_ts); 

[h,density,xmesh,cdf]=kde(TS_clean,2^14,min(TS_clean),max(TS_clean)*1.07); % We expand the upper limit.  

Kernelt='Triw'; 
Tp=linspace(min(TS_clean)-h+h/1000, max(TS_clean) + h - h/1000, n);

% New scores of the mesh (We build the mesh dense enough to reduce cost. Trick tested with success by KS test. )

[ StpFun, CDF_Kern ] = KernBW_CVAL(TS_clean, Tp, Kernelt, h, flag); 
z2=icdf('normal',CDF_Kern,0,1)';

LUT=[Tp' z2 CDF_Kern']; % Look Up Table: Original, normalised, KCDE

% New scores of the variable

[ ~, CDF_Kern_or ] = KernBW_CVAL(TS_clean, TS_clean, Kernelt, h, 0);
z=icdf('normal',CDF_Kern_or,0,1)';


[~,I]=sort(TS);


z_all = zeros(length(TS),1);
z_all(1:length(z)) = z; 

DEDN=[DED(I,1:3) z_all TS(I)];


%DED_clean = DED(i_ts,1:3);
%DEDN=[DED_clean(I,1:3) z TS_clean(I)];

end

