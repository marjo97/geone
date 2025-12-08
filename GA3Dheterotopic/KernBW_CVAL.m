function [ StpFun, CDF_Kern ] = KernBW_CVAL(TS, Tp, Kernelt, Bandw, fig_Flag)

% This function plots the step function CDF for a timeseries and the CDF approximation using Kernel functions.
%
% INPUTS:
% TS: The sample values of the time series. N x 1
% Tp: The prediction locations of the time series. NT x 1
% Kernelt: The Kernel to be used. 
% Bandw: The bandwidth to be used
% fig_Flag: Do we want figure? 0 for no. 
%
%      *******  Kernel choices:         ******
%               Exponential:    'Expo'
%               Epanechnikov:   'Quad'
%               Triweight:      'Triw'
%               Uniform:        'Unif'
%               Tricubic:       'Tric'
%               Bitriangular:   'Tria'
%               Sphehrical:     'Sphe'
%
% OUTPUTS:
% StpFun: Step CDF function evaluated at the Tp points.
% CDF_Kern: CDF estimated using the integration of the chosen kernel function
%
% REQUIRES: 
% kernel_s, kernel_i

Z=TS; h=Bandw;

NT=length(Tp);
x=sort(Tp); 

Za=sort(TS); 
N=length(Za);

B(NT)=0;
EPAN=0;
for i=1:NT
    EPAN=EPAN+1;
    B(EPAN)=sum(Z<=x(i)) / N;
end

if fig_Flag~=0
figure(2)
axes1 = axes('Parent',2);
plot(x,B,'-','Linewidth',1.5);
hold on
xlabel('Z')
ylabel('Culmulative probability')
set(axes1,'FontSize',14);
legend('step CDF','Location','southeast');
end


%% EXPO
% This is for infinite kernels
% Fixed bandwidths, as an infinite kernel it accounts for all neighbors

if strcmpi(Kernelt,'Expo')==1 || strcmpi(Kernelt,'Gaus')==1

    h2=num2str(h);
    tit1=strcat(Kernelt,' h=',h2);

    t0=tic;
    EPAN=0;
    for i=1:NT %Estimates the kernel in NT points from N points.
        EPAN=EPAN+1;
        Zsum=0;
        for j=1:N
            a=Za(j);
            ZZ=kernel_i(x(i),a,h,Kernelt) - kernel_i(x(1),a,h,Kernelt);
            Zsum=Zsum+ZZ;
        end
        B2(EPAN)=sum( Zsum  / (N*h) );
    end
    t1=toc(t0);
    
    if fig_Flag~=0
        figure(2)
        plot(x,B2/max(B2),'r');
        ylim([0 1.01]);
        legend('step CDF',tit1,'Location','southeast')
        set(gcf, 'Position',  [100, 100, 700, 500])
    end
end

%% compact

if strcmpi(Kernelt,'Expo')~=1 && strcmpi(Kernelt,'Gaus')~=1

    h2=num2str(h); tit1=strcat(Kernelt,' K, h=',h2);
    

    t0=tic;
    EPAN=0;
    for i=1:NT %Estimates the kernel in NT points from N points.
        EPAN=EPAN+1;
        Zsum=0;
        for j=1:N
            a=Za(j);
            if x(i)<a-h
                ZZ=0;
            elseif x(i)>a+h
                ZZ=kernel_i(a+h,a,h,Kernelt) - kernel_i(a-h,a,h,Kernelt); 
            else
                ZZ=kernel_i(x(i),a,h,Kernelt) - kernel_i(a-h,a,h,Kernelt);
            end
            Zsum=Zsum+ZZ;
        end
        B2(EPAN)=sum( Zsum  / (N*h) );
    end
    t1=toc(t0);

    if fig_Flag~=0    
        figure(2)
        plot(x,B2,'r');
        hold on
        ylim([0 1.01]);

        legend('step CDF',tit1,'Location','southeast')
        set(gcf, 'Position',  [100, 100, 700, 500])
    end

end

CDF_Kern=B2; StpFun=B; % /max(B2)


end

