%Strong convergence and stability analysis of the stochastic Euler dynamics
%Madalena Roque, University of Manchester, 2026 - 
%
%Estimate the mean square truncation error of stochastic Euler
%dynamics for Lorenz-63 with intial condition u(0) = [-10;-1;40].

clear

%Lorenz-63
f = @(u) [10*(u(2) - u(1));
           u(1)*(28 - u(3)) - u(2);
           u(1)*u(2) - 8/3*u(3)];

%initial condition 
u0 =  [-10;-1;40];

m = length(u0);

T_end = 1;

%reference solution 

opts = odeset('RelTol',1e-12,'AbsTol',1e-14, 'Maxstep', 1e-5);
[t_ref, u_ref] = ode45(@(t,u) f(u), [0, T_end], u0, opts); % outputs are column vectors 

hs = [0.001,0.0001]; %values of stepsize parameter being tested do 0.001 
Js = 100000; %number of trajectories simulated 

Ts = 2.^(-15:-6); % epsilon values (final times to test)
N_Ts = size(Ts, 2); % number of columns of Ts 

%interpolate 
U_ref = interp1(t_ref, u_ref, Ts, 'linear'); % N_Ts x 3
U_ref = U_ref.'; %3 x n_Ts

%preallocate containers for errors 

for i = 1:3 

    U_err_norm_sq{i} = zeros(Js, N_Ts);
end 

%Monte Carlo loops 

for i=1:3

    for j =1:Js

        if mod(j,50000) == 0

        disp(['Iteration j = ',num2str(j)]) %see progress every 50,000 steps 
        end

        for nt = 1:N_Ts
            
            if i==3 
                h = Ts(nt); %testing when epsilon = h 
            else 
                h = hs(i); 
            end 


            T=0; 
            DT =[]; 
            ijk = 1;

            DT_new = exprnd(h, ceil(20*T_end/h),1); % generates 'enough' stepsizes of dimension 1, with mean h 

            while T(end) < Ts(nt)

                T = [T T(end)+ DT_new(ijk)];
                DT = [DT DT_new(ijk)];
                ijk = ijk +1;
            end 

            T(end) = Ts(nt);
            DT(end) = Ts(nt) - T(size(T,2)-1);
            N_T = size(DT,2);

            U = u0;

            for k = 1:N_T
                U = U + DT(k)*f(U);
            end 
            
            U_err_norm_sq{i}(j,nt) = sum((U - U_ref(:,nt)).^2); %sum of squared errors

        end 
    end
            
    
end 



for i =1:3

    %centiles 
    q05 = quantile(U_err_norm_sq{i}, 0.05, 1);
    q95 = quantile(U_err_norm_sq{i}, 0.95, 1);

    plot_mse = mean(U_err_norm_sq{i},1);

    subplot(1,3,i)

    p1 = loglog(Ts, plot_mse, 'ko-', 'LineWidth', 1.5, 'MarkerSize', 5, 'MarkerFaceColor','k');

    hold on

    % 5-95% band
    p2 = fill([Ts, fliplr(Ts)], ...
     [q05, fliplr(q95)], ...
     [0.9 0.3 0.3], ...
     'EdgeColor', 'none','FaceAlpha',0.20);

    p3 = loglog(Ts, Ts.^4, 'k--', 'LineWidth', 1.0);

    hold off 

    grid off

    xlabel('$\varepsilon$','Interpreter','latex')
    ylabel('MSE','Interpreter','latex')

    if i == 3
        title('$h=\varepsilon$','Interpreter','latex')
    else
        title(['$h=', num2str(hs(i)), '$'],'Interpreter','latex')
    end
    set(gca,'FontSize',17)
end 
 
legend([p1,p2,p3],{'$\widehat{\mathrm{E}}[\|V(\varepsilon) -u(\varepsilon)\|^2]$','$[q_5,q_{95}] \|V(\varepsilon)-u(\varepsilon)\|^2$','$\varepsilon^4$'},'Interpreter','latex','Location','southwest', 'FontSize',17) 


save('MSELorenz.mat','U_err_norm_sq', 'Ts')