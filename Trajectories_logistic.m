%trajectories of random timestep Euler method
% applied to logistic ODE u'=u(1-u) u(0)=u_0

clear
u0 = 3.0;
u = @(t) u0*exp(t)./(1 - u0 + u0*exp(t));

T_end = 10; 
t_range = 0:0.001:T_end;
u_plot = u(t_range); % store values of u evaluated at times defined by t_range

% fix a h value 
h = 0.1;
Tn = numel(t_range);

J = 10000; % number of Monte Carlo Samples 

T_cell = cell(1, J); %stores the random timesteps generated 
U_cell = cell(1,J); %stores the approximated trajectories 

U_int = zeros(J,Tn);
U_int(:,1) = u0;


for j = 1:J

        T = 0;
        DT = [];
        ijk = 1;
        DT_new = exprnd(h,ceil(10*T_end/h),1);
        while T(end) < T_end
            T = [T T(end)+DT_new(ijk)];
            DT = [DT DT_new(ijk)];
            ijk = ijk+1;
        end
        T(end) = T_end;
        DT(end) = T_end - T(size(T,2)-1);
        N_T = size(DT,2);
        T_cell{j} = T;

        U = zeros(N_T+1,1);
        U(1) = u0;
        for k = 1:N_T
            U(k+1) = U(k) + DT(k)*U(k)*(1-U(k));
        end
        if abs(U(N_T))>10

            U_cell{j} = U;

        else
            U_cell{j} = 0;


        end
        %perform linear interpolation
        for i = 2:Tn-1
            idx = find(T <= t_range(i), 1, 'last'); % finds one index for 
            %last element that is less than or equal to value we want to 
            %interpolate at 

            %interpolate
            U_int(j,i) = (T(idx +1) - t_range (i))*U(idx)/(T(idx+1)-T(idx)) + (t_range(i) - T(idx))*U(idx+1)/(T(idx+1)-T(idx));
        end
        U_int(j,Tn) = U(N_T);
       

end

%Generateb deterministic Euler 
%u_euler = zeros(T_end/h + 1,1);
%u_euler(1) = u0;
%for n = 1:T_end/h
    %u_euler(n+1) = u_euler(n) + (h * u_euler(n) * (1 - u_euler(n)));
%end
%interpolate Euler
% Interpolate deterministic Euler results
%u_euler_int = zeros(1, Tn);
%u_euler_int = interp1(0:h:T_end, u_euler, t_range, 'linear');


u_all = U_int(:); %flattens matrix
t_all = repmat(t_range , J, 1);
t_all = t_all(:); %flattens matrix 

%so now, entries of u_all correspond to entries in t_all

u_all(u_all <=-5) = -5;

u_edges = linspace(min(u_all), max(u_all),250);
t_edges = linspace(min(t_all), max(t_all) ,250);

N = histcounts2(u_all, t_all, u_edges, t_edges);

%heatmap
imagesc(t_edges, u_edges, log1p(N))
axis xy
xlabel('$t$','Interpreter','latex', 'Fontsize',17)
ylabel('$u(t)$','Interpreter','latex', 'Fontsize',17)
colorbar

yt = yticks;
yl = string(yt);

yl(yt == -5) = "< -5";

yticklabels(yl)

set(gca,'Fontsize', 17)

figure; 
set(gca,'Fontsize', 17)
hold on 
for j = 1:J
    y = U_int(j,:);
    y(abs(y) > 10) = NaN;
    p1 = plot(t_range, y, 'Color', [0 0 0 0.15]); 
end
xlabel('$t$','Interpreter','latex')
   
p2 = plot(t_range, u_plot, 'r-', 'LineWidth',2);
%p3 = plot(t_range, u_euler_int, 'g--');
hold off

%legend([p1,p2,p3],{'Random timestep Euler trajectories','Exact solution','Euler approximation'},'Interpreter','latex','Location','northeast','FontSize',17);
legend([p1,p2],{'Random timestep Euler realisations','Exact solution'},'Interpreter','latex','Location','northeast','FontSize',17);

