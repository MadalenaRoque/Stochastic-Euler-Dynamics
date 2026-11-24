%Strong convergence and Stability analysis of the stochastic Euler dynamics 
%Madalena Roque, University of Manchester, 2026 -
%
%Generate SED trajectories for Lorenz-63 system 
%
%Lorenz-63

f = @(u) [10*(u(2) - u(1));u(1)*(28 - u(3)) - u(2);u(1)*u(2) - 8/3*u(3)];
u0 =  [-10;-1;40];


T_end = 15;

h  = 1e-4;



M = 20; %number of trajectories simulated 

U = cell(M,3);

% time grid
T_range = cell(M,1);
t = 0:h:T_end;
 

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

    U{m} = u; 
    T_range{m}=T;
end

fig = figure;
for i=1:3
subplot(3,1,i)
    for m = 1:M
    hold on 
    p1(i) = plot(T_range{m}, U{m}(i,:),'-',...
        'Linewidth', 1.5,...
        'Color',[0.5,0.5,0.5]);
    hold on 
    end
    xlabel('t');
    ylabel(sprintf('V_%d(t)', i));
    grid on;
end 

  