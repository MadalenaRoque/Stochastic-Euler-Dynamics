%Strong convergence and Stability analysis of the stochastic Euler dynamics 
%Madalena Roque, University of Manchester, 2026 - 
%
%Generate SED trajectories for the first component of Lorenz-63 
%Plot figure of statistics 

%Lorenz-63 

f = @(u) [10*(u(2) - u(1));u(1)*(28 - u(3)) - u(2);u(1)*u(2) - 8/3*u(3)];
u0 =  [-10;-1;40];


T_end = 15;

% stepsize parameter to test 
h_vals  = [1e-3, 1e-4, 1e-5, 1e-6];
n_hvals = numel(h_vals);

% tolerance for 5-95 percentile range 
tol = 2.0;

M = 20; %number of trajectories simulated 

U_interp_1= cell(n_hvals,1);
U_mean = cell(n_hvals,1);
U_5_quantile = cell(n_hvals,1);
U_95_quantile = cell(n_hvals,1);
U_quantile_range = cell(n_hvals,1);
index_dev = cell(n_hvals,1);
time_dev = cell(n_hvals,1);


for i = 1:n_hvals
    h = h_vals(i);

    t = 0:h:T_end;
    n_t = length(t);

    U_interp_1{i}= zeros(M,n_t);
    U_mean{i} = zeros(1,n_t);
    U_5_quantile{i} = zeros(1,n_t);
    U_95_quantile{i} = zeros(1,n_t);
  


    for m = 1:M
        fprintf('Simulating trajectory %d/%d...\n', m, M)

        DT_new = exprnd(h,ceil(1.5*T_end/h),1);
        T = [0;cumsum(DT_new)];
    
        idx = find(T >= T_end,1);

        %retain timesteps up to end time
        T = T(1:idx);
        T(end) = T_end;

        DT = diff(T);
        N_DT = numel(DT);

        u = zeros(3, N_DT + 1); % Initialize the state variable for the Lorenz system

        u(:,1) = u0; % Set the initial condition
        for j = 2:N_DT+1
            u(:,j) = u(:,j-1) + DT(j-1) * f(u(:,j-1)); % Update the state using Random timestep Euler 
        end

        U_interp_1{i}(m,:) = interp1(T, u(1,:), t, 'linear'); 
    end
    U_mean{i} = mean(U_interp_1{i}, 1);

    U_5_quantile{i} = quantile(U_interp_1{i}, 0.05, 1);
    U_95_quantile{i} = quantile(U_interp_1{i}, 0.95, 1);

    U_quantile_range{i} = abs(U_95_quantile{i} - U_5_quantile{i});

    % find time which quantile range exceeds tolerance

    index_dev{i} = find (U_quantile_range{i} > tol,1); 
    time_dev{i} = t(index_dev{i});


end

save('RandomtimestepLorenz.mat','U_mean','U_5_quantile', 'U_95_quantile')
   


fig = figure;
for k = 1:n_hvals
    h = h_vals(k);

    t = 0:h:T_end;
    n_t = length(t);
    t_star = time_dev{k};
    idx = index_dev{k};

    %Average trajectory for first component of Lorenz for each h
    subplot(n_hvals+1,1,k)
    
    p1 = plot(t, U_mean{k},'k-', 'Linewidth', 1.5);
    hold on 

    %percentile range
    p2 = fill([t, fliplr(t)], ...
         [U_5_quantile{k}, fliplr(U_95_quantile{k})], ...
        [0.9 0.3 0.3], ...
        'EdgeColor', 'none','FaceAlpha',0.30);

    ylabel('$V_1(t)$', 'Interpreter', 'latex')
    title(sprintf('$h = %.3f$', h), ...
    'Interpreter', 'latex');
    % Mark the divergence point
    yl = ylim;   

    plot([t_star t_star], [yl(1) U_mean{k}(idx)], 'k--', 'LineWidth', 1.5)
    text(t_star, yl(1), sprintf('t^* = %.2f', t_star), ...
    'HorizontalAlignment', 'center', ...
    'VerticalAlignment', 'top');
     hold off
    legend([p1,p2], {'$\widehat{\mathrm{E}}[V_1(t)]$','$[q_5,q_{95}] V_1(t)$'},'Interpreter','latex','Location','southeast', 'FontSize',17) 
end

%Average of trajectories in one figure

subplot(n_hvals+1,1,n_hvals + 1)
hold on 


colors = lines(n_hvals);

for k = 1:n_hvals
    h = h_vals(k);

    t = 0:h:T_end;
    n_t = length(t);
    t_star = time_dev{k};
    idx = index_dev{k};

    p3(k) = plot(t(1:idx), U_mean{k}(1:idx), ...
        'Color', colors(k,:), ...
        'MarkerFaceColor', colors(k,:), ...
        'LineWidth', 1.5, ...
        'DisplayName', sprintf('$h = %.3g$', h));

    % Mark the divergence point
     plot(t_star, U_mean{k}(idx), 'o', ...
        'Color', colors(k,:), ...
        'HandleVisibility', 'off');

    yl = ylim;   

    plot([t_star t_star], [yl(1) U_mean{k}(idx)], ...
        'Color', colors(k,:),...
        'LineStyle', '--',...
        'LineWidth', 1.5)
    text(t_star, yl(1), sprintf('t^* = %.2f', t_star), ...
    'HorizontalAlignment', 'center', ...
    'VerticalAlignment', 'top');
end
    xlabel('$t$', 'Interpreter', 'latex');
    ylabel('$\widehat{\mathrm{E}}[V_1(t)]$', 'Interpreter', 'latex');
    hold off

%Editing - labels

subplot(5,1,1)
title("$h=10^{-3}$", 'Interpreter', 'Latex')
subplot(5,1,2)
title("$h=10^{-4}$", 'Interpreter', 'Latex')
subplot(5,1,3)
title("$h=10^{-5}$", 'Interpreter', 'Latex')
subplot(5,1,4)
title("$h=10^{-6}$", 'Interpreter', 'Latex')
subplot(5,1,5)
legend( p3,{ "$h = 10^{-3}$", "$h = 10^{-4}$", "$h = 10^{-5}$", "$h = 10^{-6}$"}, 'Interpreter', 'latex')