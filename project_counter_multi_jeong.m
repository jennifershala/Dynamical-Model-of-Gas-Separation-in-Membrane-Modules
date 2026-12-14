clear all;
N = 400;

% Geometry, everything in [m]
geometry = struct('L', 0.5, ...
                  'Nf', 20000, ...
                  'D', 0.1, ...
                  'Di', 200*1e-6, ...
                  'Do', 400*1e-6);


% CALCULATION OF INITIAL CONDITIONS
nR_F_SS = 0.35;
nP_F_SS = 0; 

feed_SS = [nR_F_SS, nP_F_SS];

% component feed condition
xR_CO2_F_SS = 0.13; xR_CH4_F_SS = 0.85; xR_N2_F_SS = 0.02;
xP_CO2_F_SS = 0; xP_CH4_F_SS = 1; xP_N2_F_SS = 0;

xR_F_SS = [xR_CO2_F_SS, xR_CH4_F_SS, xR_N2_F_SS];
xP_F_SS = [xP_CO2_F_SS, xP_CH4_F_SS, xP_N2_F_SS];

% conditions inside the membrane
% T [kelvin], P [Pa]
conditions_SS = struct('T', 298.15, ...
                      'pR', 3.5*1e6, ...
                      'pP', 1*1e5);

permeances = [1.48673*1e-8, 5.0897*1e-10, 4.7548*1e-10];

% COMMENT: FSOLVE CAN BE SENSITIVE TO WRONG GUESS
% Using feed values as guess for initial cond in compartments
xR_CO2_guess = xR_CO2_F_SS*ones(1,N);
xR_CH4_guess = xR_CH4_F_SS*ones(1,N);
xR_N2_guess = xR_N2_F_SS*ones(1,N);

xP_CO2_guess = xP_CO2_F_SS*ones(1,N);
xP_CH4_guess = xP_CH4_F_SS*ones(1,N);
xP_N2_guess = xP_N2_F_SS*ones(1,N);

y_guess = [xR_CO2_guess(:); xR_CH4_guess(:); xR_N2_guess(:);
    xP_CO2_guess(:); xP_CH4_guess(:); xP_N2_guess(:)];

initial_con = fsolve(@(y) model_SS_counter_multi_jeong(y, N, feed_SS, ...
    xR_F_SS, xP_F_SS, permeances, geometry, conditions_SS), y_guess);

xR_CO2_init = initial_con(1:N,:);
xR_CH4_init = initial_con(N+1:2*N,:);
xR_N2_init = initial_con(2*N+1:3*N,:);

xP_CO2_init = initial_con(3*N+1:4*N,:);
xP_CH4_init = initial_con(4*N+1:5*N,:);
xP_N2_init = initial_con(5*N+1:6*N,:);


%========================================================================

% CALCULATION OF DYNAMIC RESPONSE

% feed/boundary conditions, nR, nP
nR_F = 0.35;
nP_F = 0; 

feed = [nR_F, nP_F];

% component feed condition
xR_CO2_F= 0.10; xR_CH4_F = 0.80; xR_N2_F = 0.10;
xP_CO2_F = 0; xP_CH4_F = 1; xP_N2_F = 0;

xR_F = [xR_CO2_F, xR_CH4_F, xR_N2_F];
xP_F = [xP_CO2_F, xP_CH4_F, xP_N2_F];

% conditions in membrane
conditions = struct('T', 298.15, ...
                    'pR', 3.5*1e6, ...
                    'pP', 1*1e5);


% results are xR and xP
tspan = [0,20];
time =  dimensionlessTime_multi_jeong(tspan, feed, N, geometry, conditions);

sol = ode15s(@(t,y) model_counter_multi_jeong(t, y, N, feed, ...
    xR_F, xP_F, permeances, geometry, conditions), time, initial_con);

t_sol = sol.x;
xR_CO2_sol = sol.y(1:N,:);
xR_CH4_sol = sol.y(N+1:2*N,:);
xR_N2_sol = sol.y(2*N+1:3*N,:);

xP_CO2_sol = sol.y(3*N+1:4*N,:);
xP_CH4_sol = sol.y(4*N+1:5*N,:);
xP_N2_sol = sol.y(5*N+1:6*N,:);

xR_sol = [xR_CO2_sol; xR_CH4_sol; xR_N2_sol];
xP_sol = [xP_CO2_sol; xP_CH4_sol; xP_N2_sol];

% calculating stream profile
[nR_sol, nP_sol] = flowCalculator_counter_multi(xR_sol, xP_sol, feed, geometry, permeances, conditions);

% Verifying dynamic solution with steady state solution for same
% distrubance
xR_CO2_dyn = xR_CO2_sol(:,end);
xR_CH4_dyn = xR_CH4_sol(:,end);
xR_N2_dyn = xR_N2_sol(:,end);

xP_CO2_dyn = xP_CO2_sol(:,end);
xP_CH4_dyn = xP_CH4_sol(:,end);
xP_N2_dyn = xP_N2_sol(:,end);

disp("====================================================")

SS_new = fsolve(@(y) model_SS_counter_multi_jeong(y, N, feed, ...
    xR_F, xP_F, permeances, geometry, conditions), y_guess);

xR_CO2_SS = initial_con(1:N,:);
xR_CH4_SS = initial_con(N+1:2*N,:);
xR_N2_SS = initial_con(2*N+1:3*N,:);

xP_CO2_SS = initial_con(3*N+1:4*N,:);
xP_CH4_SS = initial_con(4*N+1:5*N,:);
xP_N2_SS = initial_con(5*N+1:6*N,:);


xR_CO2_diff = sum(xR_CO2_dyn - xR_CO2_SS);
xR_CH4_diff = sum(xR_CH4_dyn - xR_CH4_SS);
xR_N2_diff = sum(xR_N2_dyn - xR_N2_SS);

xP_CO2_diff = sum(xP_CO2_dyn - xP_CO2_SS);
xP_CH4_diff = sum(xP_CH4_dyn - xP_CH4_SS);
xP_N2_diff = sum(xP_N2_dyn - xP_N2_SS);

diff_vec = [xR_CO2_diff, xR_CH4_diff, xR_N2_diff,
    xP_CO2_diff, xP_CH4_diff, xP_N2_diff];

names = (["xR CO2", "xR CH4", "xR N2", ...
    "xP CO2", "xP CH4", "xP N2"]);

% for i=1:numel(diff_vec)
%     fprintf("Difference between endpoint, dynamic and steady state for %s :%.4f\n", names(i), diff_vec(i))
% end
%========================================================================

n_comps = numel(xR_F);

% comparing the profiles graphically
figure
for i=1:n_comps
    idxR = i;
    idxP = (n_comps + i);

    subplot(2,3,idxR)
    hold on
    plot(t_sol, xR_sol((i-1)*N + 1 : i*N,:))
    title(names(idxR) + " dynamics, counter-current")
    hold off

    subplot(2,3,idxP)
    hold on
    plot(t_sol, xP_sol((i-1)*N + 1 : i*N,:))
    title(names(idxP) + " dynamics, counter-current")
    hold off

end
% 
% figure
% subplot(1,2,1)
% plot(t_sol, nR_sol)
% title("nR stream")
% 
% subplot(1,2,2)
% plot(t_sol, nP_sol)
% title("nP stream")


%======================================================================

% find recovery, purity, stage cut
% first check if steady state has been reached

is_SS = ([
xR_CO2_sol(:,end);
xR_CH4_sol(:,end);
xR_N2_sol(:,end);
xP_CO2_sol(:,end);
xP_CH4_sol(:,end);
xP_N2_sol(:,end)] - [
xR_CO2_sol(:,end-5);
xR_CH4_sol(:,end-5);
xR_N2_sol(:,end-5);
xP_CO2_sol(:,end-5);
xP_CH4_sol(:,end-5);
xP_N2_sol(:,end-5)]);

disp("================================================================")
if is_SS < 1e-3
    disp("Solution has reached steady-state")
else
    disp("Solution has not reached steady-state, increase time horizon")
end
disp("================================================================")


% CALCULATION OF RECOVERY, PURITY AND STAGE-CUT

% normalized
co2_recovery = nP_sol(1,end)*xP_CO2_sol(end,end)/xR_CO2_F; 
permeate_purity = xP_CO2_sol(end,end);
stage_cut = nP_sol(1,end);

disp("Resulting data from solution (dimensionless), " + ...
    "using last compartment (outlet):")
fprintf("CO2 recovery: %.4f\n", co2_recovery);
fprintf("Permeate purity: %.4f\n", permeate_purity);
fprintf("Stage_cut: %.4f\n", stage_cut);

disp("================================================================")

%=======================================================================
% VALIDATION OF JEONG'S RESULTS

conditions_val = struct('T', 298.15, ...
                      'pR', 15*1e5, ...
                      'pP', 1*1e5);

conditions_val_dist = struct('T', 298.15, ...
                      'pR', 20*1e5, ...
                      'pP', 1*1e5);


tspan_val = [0,80];
tspan_val_dist = [80,200];

time_val =  dimensionlessTime_multi_jeong(tspan_val, feed_SS, N, geometry, conditions_val);
time_val_dist =  dimensionlessTime_multi_jeong(tspan_val_dist, feed_SS, N, geometry, conditions_val_dist);


initial_val = fsolve(@(y) model_SS_counter_multi_jeong(y, N, feed_SS, ...
    xR_F_SS, xP_F_SS, permeances, geometry, conditions_val), y_guess);

sol_val = ode15s(@(t,y) model_counter_multi_jeong(t, y, N, feed_SS, ...
    xR_F_SS, xP_F_SS, permeances, geometry, conditions_val), time_val, initial_val);

% FEED SOLUTION FROM LAST DYNAMIC SOLVER AS INITIAL COND. FOR NEW
sol_dist = ode15s(@(t,y) model_counter_multi_jeong(t, y, N, feed_SS, ...
    xR_F_SS, xP_F_SS, permeances, geometry, conditions_val_dist), time_val_dist, sol_val.y(:,end));


t_v = dimensionlessTime_multi_jeong_inverse(sol_val.x,feed_SS,N,geometry,conditions_val);
xR_CO2_v = sol_val.y(1:N,:);
xR_CH4_v = sol_val.y(N+1:2*N,:);
xR_N2_v = sol_val.y(2*N+1:3*N,:);

xP_CO2_v = sol_val.y(3*N+1:4*N,:);
xP_CH4_v = sol_val.y(4*N+1:5*N,:);
xP_N2_v = sol_val.y(5*N+1:6*N,:);

[nR_val, nP_val] = flowCalculator_counter_multi(sol_val.y(1:3*N,:), ...
    sol_val.y(3*N+1:6*N,:), feed_SS, geometry, permeances, conditions_val);


t_vd = dimensionlessTime_multi_jeong_inverse(sol_dist.x,feed_SS,N,geometry,conditions_val_dist);
xR_CO2_vd = sol_dist.y(1:N,:);
xR_CH4_vd = sol_dist.y(N+1:2*N,:);
xR_N2_vd = sol_dist.y(2*N+1:3*N,:);

xP_CO2_vd = sol_dist.y(3*N+1:4*N,:);
xP_CH4_vd = sol_dist.y(4*N+1:5*N,:);
xP_N2_vd = sol_dist.y(5*N+1:6*N,:);

[nR_dist, nP_dist] = flowCalculator_counter_multi(sol_dist.y(1:3*N,:), ...
    sol_dist.y(3*N+1:6*N,:), feed_SS, geometry, permeances, conditions_val_dist);

% PUT SOLUTIONS TOGETHER
t = [t_v,t_vd(2:end)];
xR_CO2 = [xR_CO2_v, xR_CO2_vd(:,2:end)];
xR_CH4 = [xR_CH4_v,xR_CH4_vd(:,2:end)];
xR_N2 = [xR_N2_v, xR_N2_vd(:,2:end)];
nR = [nR_val, nR_dist(:,2:end)].*feed_SS(1); % RE-SCALING FLOW

xP_CO2 = [xP_CO2_v, xP_CO2_vd(:,2:end)];
xP_CH4 = [xP_CH4_v,xP_CH4_vd(:,2:end)];
xP_N2 = [xP_N2_v, xP_N2_vd(:,2:end)];
nP = [nP_val, nP_dist(:,2:end)].*feed_SS(1); 


z = linspace(0,geometry.L, N);

plotHeatmaps(t, z, {nR,xR_CH4, xR_CO2, xR_N2}, ...
    {'n R','x CH4', 'x CO2', 'x N2'}, ...
    80, 'Bore side - retentate');

plotHeatmaps(t, z, {nP,xP_CH4, xP_CO2, xP_N2}, ...
    {'n P','y CH4', 'y CO2', 'y N2'}, ...
    80, 'Shell side - permeate');

%=========================================================================