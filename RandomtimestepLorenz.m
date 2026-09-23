%Strong convergence and Stability analysis of stochastic Euler dynamics 

%Generate SED trajectories for the first component of Lorenz 
%plot figure of statistics 
%Lorenz system 

f = @(u) [10*(u(2) - u(1));u(1)*(28 - u(3)) - u(2);u(1)*u(2) - 8/3*u(3)];
u0 =  [-10;-1;40];


T_end = 15;

h_vals  = [1e-3, 1e-4,1e-5,1e-6];
n_hvals = numel(h_vals);


%common time grid


M = 20; %number of trajectories simulated 

U_interp_1= cell(n_hvals,1);
U_mean = cell(n_hvals,1);
U_5_quantile = cell(n_hvals,1);
U_95_quantile = cell(n_hvals,1);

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
            u(:,j) = u(:,j-1) + DT(j-1) * f(u(:,j-1)); % Update the state using the Lorenz equations
        end

        U_interp_1{i}(m,:) = interp1(T, u(1,:), t, 'linear'); 
    end
    U_mean{i} = mean(U_interp_1{i}, 1);
    U_5_quantile{i} = quantile(U_interp_1{i}, 0.05, 1);
    U_95_quantile{i} = quantile(U_interp_1{i}, 0.95, 1);
end

fig = figure;
for k = 1:n_hvals
    h = h_vals(k);

    t = 0:h:T_end;
    n_t = length(t);

    subplot(n_hvals,1,k)
    
    plot(t, U_mean{k}, 'Linewidth',1,'Color', [0 0 0 0.3])
    hold on 
    fill([t, fliplr(t)], ...
         [U_5_quantile{k}, fliplr(U_95_quantile{k})], ...
        [0.9 0.3 0.3], ...
        'EdgeColor', 'none','FaceAlpha',0.30)
    hold off
end

save(fig,'RandomtimestepLorenz.fig')
   


