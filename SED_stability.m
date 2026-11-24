%Strong convergence and Stability analysis of the stochastic Euler dynamics 
%Madalena Roque, University of Manchester, 2026 - 
%
%Stability of stochastic EUler dynamics for ODE u'=Au with u(0)= [1,1]
%A = [0 1; -4 -2]
%A = [-2 -1; 1 -2];
%Store results 

clear

u0 = [1.0;1.0]; % inital condition - column vector 
T_end = 60; 

%A = [0 1; -4 -2];
A = [-2 -1; 1 -2];

% u' = Au 
%alpha = 1;
%beta = sqrt(3); 

alpha = 2;
beta = 1;

% Sampling waiting times
hs = [0.125, 0.25, 0.5,1.0]*alpha/(alpha^2 + beta^2);

J= 100000;

Ts = 0:1:T_end; 
N_Ts = size(Ts,2);%number of collumns ]

U_all = cell(1, numel(hs));
U_norm_squared = cell(1, numel(hs));
plot_means = cell(1, numel(hs));
plot_sd = cell(1, numel(hs));

for i = 1:4
 
    U_all{i} = zeros(2,J,N_Ts);
   
    h = hs(i);
    disp(['h = ',num2str(h)])
    U_diff = zeros(J,N_Ts);
    U_all{i}(:,:,1) = u0.*ones(1,J); 

    for j = 1:J

        if mod(j,50000) == 0

        disp(['Iteration j = ',num2str(j)]) %see progress every 50,000 steps 
        end

        for nt = 2:N_Ts
            T = 0;
            DT = [];
            ijk = 1;
            DT_new = exprnd(h,ceil(10*T_end/h),1);
            while T(end) < Ts(nt)
                T = [T T(end)+DT_new(ijk)];
                DT = [DT DT_new(ijk)];
                ijk = ijk+1;
            end
            T(end) = Ts(nt);
            DT(end) = Ts(nt) - T(size(T,2)-1);
            N_T = size(DT,2);
        
        
            U = zeros(2,N_T+1);
            U(:,1) = u0;
            for k = 1:N_T
                U(:,k+1) = U(:,k) + DT(k)*f(U(:,k));
            end
            U_all{i}(:,j,nt) = U(:,end);
        end

    end



    U_norm_squared = squeeze(sum(U_all{i}.^2,1));
    plot_means{i} = mean(U_norm_squared,1);
    plot_sd{i} = std(U_norm_squared ,0,1); % unbiased estimator 

end 


%define function f(u) = Au
function y = f(u)
    y = [ -2*u(1) - u(2); u(1)-2*u(2)];
end


%save('SEDstability2.mat','plot_means', 'plot_sd')
save('SEDstability2.mat','plot_means', 'plot_sd')