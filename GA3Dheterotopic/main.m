%% Gaussian Anamorphosis
% This script performs 3D multivariate Gaussian Anamorphosis with KCDE on heterotopic data. 
% OUTPUT 
% 1. DATA: [DATAZ1 DATAZ2 GA DATALL]
% NOTE: Data should be X Y Z Variable1 Variable2(auxiliary)
% NOTE: Z2 as the auxiliary variable should not have NaN.
% 2. LUTable for each variable

%% Load XT
disp('Load X Y Z Z1 Z2 ...')

[DEDN,LUTZ1,~] = GA_KDCE_3D([X Y Z Z1],'Triw',20000, 0);
DEDZ1=DEDN; 
[DEDN,LUTZ2,~] = GA_KDCE_3D([X Y Z Z2],'Triw',20000, 0);
DEDZ2=DEDN;

GA=1;

% Look for  rows

DEDALL=DEDZ2(:,1:3);

[~, locZ1] = ismember(DEDZ2(:,1:3), DEDZ1(:,1:3), 'rows'); 
i_trans_z1 = isnan(DEDZ1(:,5));

DEDZ1(i_trans_z1 == 1,4) = nan;
DEDALL(:,4)=DEDZ1(locZ1,4); DEDALL(:,5)=DEDZ1(locZ1,5);
DEDALL(:,6)=DEDZ2(:,4); DEDALL(:,7)=DEDZ2(:,5);

save DATA DEDZ1 DEDZ2 GA DEDALL
save LUTable LUTZ1 LUTZ2
