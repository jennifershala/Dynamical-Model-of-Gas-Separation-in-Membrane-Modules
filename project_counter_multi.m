
clear all;

N = 400;

% Geometry, everything in [m]
geometry = struct('L', 0.4, ...
                  'Nf', 20000, ...
                  'D', 0.1, ...
                  'Di', 200*1e-6, ...
                  'Do', 400*1e-6);
% effective surface area 10^2

% feed/boundary conditions, nR, nP
% conversion for Kaldis
Vm = 8.314*273.15/101325; % cm3/mol
mol = 1/Vm; % cm3(STP) -> mol
h = 1/3600; % h -> s
conv_flow = mol*h;


% CALCULATION OF INITIAL CONDITIONS
nR_F_SS = 500*conv_flow;
nP_F_SS = 0; 

feed_SS = [nR_F_SS, nP_F_SS];

% component feed condition
xR_H2_F_SS = 0.5; xR_CO2_F_SS = 0.20; xR_CH4_F_SS = 0.2; xR_C2H6_F_SS = 0.1;
xP_H2_F_SS = 0; xP_CO2_F_SS = 0; xP_CH4_F_SS = 0; xP_C2H6_F_SS = 0;

xR_F_SS = [xR_H2_F_SS, xR_CO2_F_SS, xR_CH4_F_SS, xR_C2H6_F_SS];
xP_F_SS = [xP_H2_F_SS, xP_CO2_F_SS, xP_CH4_F_SS, xP_C2H6_F_SS];

% conditions inside the membrane
% T [kelvin], P [Pa]
conditions_SS = struct('T', 273.15 + 40, ...
                      'pR', 20*1e5, ...
                      'pP', 1*1e5);


% Permeances, H2, CO2, CH4, C2H6, from Kaldis
% conversion from cm3(STP)/cm2.s.cmHg -> mol/m2.Pa.s
% Vm = 8.314*273.15/101325*1e6; % cm3/mol
% mol = 1/Vm; % cm3(STP)
% Pa = 101325/760*10; % cmHg -> Pa
% conv = mol*1e4/Pa

conv = 3.346e-4; % to convert to [mol/m2.Pa.s]
perm_ref = [2.9, 0.93, 0.037, 0.0064]*1e-4*conv; % permeance from article
Ep = [13.9, 12.3, 9.3, 7.7]*1e3; % activation energies
T_ref = 313.15; T = conditions_SS.T; R = 8.314;

permeances = perm_ref.*exp(-Ep/R.*(1/T - 1/T_ref));

% COMMENT: FSOLVE CAN BE SENSITIVE TO WRONG GUESS
% Using feed values as guess for initial cond in compartments
xR_H2_guess = xR_H2_F_SS*ones(1,N);
xR_CO2_guess = xR_CO2_F_SS*ones(1,N);
xR_CH4_guess = xR_CH4_F_SS*ones(1,N);
xR_C2H6_guess = xR_C2H6_F_SS*ones(1,N);

xP_H2_guess = xP_H2_F_SS*ones(1,N);
xP_CO2_guess = xP_CO2_F_SS*ones(1,N);
xP_CH4_guess = xP_CH4_F_SS*ones(1,N);
xP_C2H6_guess = xP_C2H6_F_SS*ones(1,N);

y_guess = [xR_H2_guess(:); xR_CO2_guess(:); xR_CH4_guess(:); xR_C2H6_guess(:);
    xP_H2_guess(:); xP_CO2_guess(:); xP_CH4_guess(:); xP_C2H6_guess(:)];

initial_con = fsolve(@(y) model_SS_counter_multi(y, N, feed_SS, ...
    xR_F_SS, xP_F_SS, permeances, geometry, conditions_SS), y_guess);

xR_H2_init = initial_con(1:N,:);
xR_CO2_init = initial_con(N+1:2*N,:);
xR_CH4_init = initial_con(2*N+1:3*N,:);
xR_C2H6_init = initial_con(3*N+1:4*N,:);

xP_H2_init = initial_con(4*N+1:5*N,:);
xP_CO2_init = initial_con(5*N+1:6*N,:);
xP_CH4_init = initial_con(6*N+1:7*N,:);
xP_C2H6_init = initial_con(7*N+1:8*N,:);


%========================================================================

% CALCULATION OF DYNAMIC RESPONSE

% feed/boundary conditions, nR, nP
nR_F = 500*conv_flow;
nP_F = 0; 

feed = [nR_F, nP_F];

% component feed condition
xR_H2_F = 0.675; xR_CO2_F = 0.115; xR_CH4_F = 0.167; xR_C2H6_F = 0.043;
xP_H2_F = 0; xP_CO2_F = 0; xP_CH4_F = 0; xP_C2H6_F = 0;

xR_F = [xR_H2_F, xR_CO2_F, xR_CH4_F, xR_C2H6_F];
xP_F = [xP_H2_F, xP_CO2_F, xP_CH4_F, xP_C2H6_F];

% conditions in membrane
conditions = struct('T', 273.15 + 40, ...
                   'pR', 20*1e5, ...
                   'pP', 1*1e5);


% results are xR and xP
tspan = [0,0.8];
time =  dimensionlessTime_multi(tspan, feed, N, geometry, conditions);

sol = ode15s(@(t,y) model_counter_multi(t, y, N, feed, ...
    xR_F, xP_F, permeances, geometry, conditions), time, initial_con);

t_sol = sol.x;
xR_H2_sol = sol.y(1:N,:);
xR_CO2_sol = sol.y(N+1:2*N,:);
xR_CH4_sol = sol.y(2*N+1:3*N,:);
xR_C2H6_sol = sol.y(3*N+1:4*N,:);

xP_H2_sol = sol.y(4*N+1:5*N,:);
xP_CO2_sol = sol.y(5*N+1:6*N,:);
xP_CH4_sol = sol.y(6*N+1:7*N,:);
xP_C2H6_sol = sol.y(7*N+1:8*N,:);

xR_sol = [xR_H2_sol; xR_CO2_sol; xR_CH4_sol; xR_C2H6_sol];
xP_sol = [xP_H2_sol; xP_CO2_sol; xP_CH4_sol; xP_C2H6_sol];

% calculating stream profile
[nR_sol, nP_sol] = flowCalculator_counter_multi(xR_sol, xP_sol, feed, geometry, permeances, conditions);

% Verifying dynamic solution with steady state solution for same
% distrubance
xR_H2_dyn = xR_H2_sol(:,end);
xR_CO2_dyn = xR_CO2_sol(:,end);
xR_CH4_dyn = xR_CH4_sol(:,end);
xR_C2H6_dyn = xR_C2H6_sol(:,end);

xP_H2_dyn = xP_H2_sol(:,end);
xP_CO2_dyn = xP_CO2_sol(:,end);
xP_CH4_dyn = xP_CH4_sol(:,end);
xP_C2H6_dyn = xP_C2H6_sol(:,end);

disp("====================================================")

xR_H2_guess_SS = xR_H2_F*ones(1,N);
xR_CO2_guess_SS = xR_CO2_F*ones(1,N);
xR_CH4_guess_SS = xR_CH4_F*ones(1,N);
xR_C2H6_guess_SS = xR_C2H6_F*ones(1,N);

xP_H2_guess_SS = xP_H2_F*ones(1,N);
xP_CO2_guess_SS = xP_CO2_F*ones(1,N);
xP_CH4_guess_SS = xP_CH4_F*ones(1,N);
xP_C2H6_guess_SS = xP_C2H6_F*ones(1,N);

y_guess_SS = [xR_H2_guess_SS(:); xR_CO2_guess_SS(:); xR_CH4_guess_SS(:); xR_C2H6_guess_SS(:);
    xP_H2_guess_SS(:); xP_CO2_guess_SS(:); xP_CH4_guess_SS(:); xP_C2H6_guess_SS(:)];

SS_new = fsolve(@(y) model_SS_counter_multi(y, N, feed, ...
    xR_F, xP_F, permeances, geometry, conditions), y_guess_SS);

xR_H2_SS = SS_new(1:N,:);
xR_CO2_SS = SS_new(N+1:2*N,:);
xR_CH4_SS = SS_new(2*N+1:3*N,:);
xR_C2H6_SS = SS_new(3*N+1:4*N,:);

xP_H2_SS = SS_new(4*N+1:5*N,:);
xP_CO2_SS = SS_new(5*N+1:6*N,:);
xP_CH4_SS = SS_new(6*N+1:7*N,:);
xP_C2H6_SS = SS_new(7*N+1:8*N,:);


xR_H2_diff = max(abs((xR_H2_dyn - xR_H2_SS)));
xR_CO2_diff = max(abs((xR_CO2_dyn - xR_CO2_SS)));
xR_CH4_diff = max(abs((xR_CH4_dyn - xR_CH4_SS)));
xR_C2H6_diff = max(abs((xR_C2H6_dyn - xR_C2H6_SS)));

xP_H2_diff = max(abs((xP_H2_dyn - xP_H2_SS)));
xP_CO2_diff = max(abs((xP_CO2_dyn - xP_CO2_SS)));
xP_CH4_diff = max(abs((xP_CH4_dyn - xP_CH4_SS)));
xP_C2H6_diff = max(abs((xP_C2H6_dyn - xP_C2H6_SS)));

diff_vec = [xR_H2_diff, xR_CO2_diff, xR_CH4_diff, xR_C2H6_diff,
    xP_H2_diff, xP_CO2_diff, xP_CH4_diff, xP_C2H6_diff];

names = (["x_R H_2", "x_R CO_2", "x_R CH_4", "x_R C_2H_6", ...
    "x_P H_2", "x_P CO_2", "xP CH_4", "x_P C_2H_6"]);

for i=1:numel(diff_vec)
    fprintf("Difference between endpoint, dynamic and steady state for %s :%.4f\n", names(i), diff_vec(i))
end
%========================================================================

n_comps = numel(xR_F);

% % comparing the profiles graphically
figure
for i=1:n_comps
    idxR = i;
    idxP = (n_comps + i);

    subplot(2,4,idxR)
    hold on
    plot(t_sol, xR_sol((i-1)*N + 1 : i*N,:))
    title(names(idxR) + " dynamics, counter-current")
    xlabel("dimensionless time")
    ylabel("molar fraction")
    hold off

    subplot(2,4,idxP)
    hold on
    plot(t_sol, xP_sol((i-1)*N + 1 : i*N,:))
    title(names(idxP) + " dynamics, counter-current")
    xlabel("dimensionless time")
    ylabel("molar fraction")
    hold off

end


figure
subplot(1,2,1)
plot(t_sol, nR_sol)
title("nR stream")
xlabel("dimensionless time")
ylabel("dimensionless flow")

subplot(1,2,2)
plot(t_sol, nP_sol)
title("nP stream")
xlabel("dimensionless time")
ylabel("dimensionless flow")


%======================================================================

% find recovery, purity, stage cut
% first check if steady state has been reached

is_SS = ([xR_H2_sol(:,end);
xR_CO2_sol(:,end);
xR_CH4_sol(:,end);
xR_C2H6_sol(:,end);
xP_H2_sol(:,end);
xP_CO2_sol(:,end);
xP_CH4_sol(:,end);
xP_C2H6_sol(:,end)] - [xR_H2_sol(:,end-5);
xR_CO2_sol(:,end-5);
xR_CH4_sol(:,end-5);
xR_C2H6_sol(:,end-5);
xP_H2_sol(:,end-5);
xP_CO2_sol(:,end-5);
xP_CH4_sol(:,end-5);
xP_C2H6_sol(:,end-5)]);

disp("================================================================")
if is_SS < 1e-3
    disp("Solution has reached steady-state")
else
    disp("Solution has not reached steady-state, increase time horizon")
end
disp("================================================================")


% CALCULATION OF RECOVERY, PURITY AND STAGE-CUT

% normalized
co2_recovery = nP_sol(1,end)*xP_CO2_sol(1,end)/xR_CO2_F; 
permeate_purity = xP_CO2_sol(1,end);
stage_cut = nP_sol(1,end);

disp("Resulting data from solution (dimensionless), " + ...
    "using last compartment (outlet):")
fprintf("CO2 recovery: %.4f\n", co2_recovery);
fprintf("Permeate purity: %.4f\n", permeate_purity);
fprintf("Stage_cut: %.4f\n", stage_cut);

disp("================================================================")

%=======================================================================
% VALIDATION OF KALDIS' RESULTS

nR_F_val = [140,200,300,400,500]*conv_flow;
nP_F_val = [0,0,0,0,0];

% nR_F_val = 0:0.1:1;
% nP_F_val = zeros(1,numel(nR_F_val));

feed_val = [nR_F_val; nP_F_val];


tspan_val = [0,100];
time_val =  dimensionlessTime_multi(tspan_val, feed_val, N, geometry, conditions);

endpoints_R = zeros(numel(nR_F_val),4);
endpoints_P = zeros(numel(nR_F_val),4);

stage_cuts_val = zeros(1,numel(nR_F_val));

for i=1:numel(nR_F_val)
    feed_val_it = feed_val(:,i)';

    sol = ode15s(@(t,y) model_counter_multi(t, y, N, feed_val_it, ...
     xR_F, xP_F, permeances, geometry, conditions), time_val, initial_con);

    sol_val_R = [sol.y(N,end); sol.y(2*N,end); sol.y(3*N,end);sol.y(4*N,end)];
    sol_val_P = [sol.y(4*N+1,end); sol.y(5*N+1,end); sol.y(6*N+1,end); sol.y(7*N+1,end)];


    xR_sol_val = ([sol.y(1:N,:); sol.y(N+1:2*N,:); ...
        sol.y(2*N+1:3*N,:); sol.y(3*N+1:4*N,:)]);

    xP_sol_val = ([sol.y(4*N+1:5*N,:); sol.y(5*N+1:6*N,:); ...
        sol.y(6*N+1:7*N,:); sol.y(7*N+1:8*N,:)]);

    % calculating stream profile
    [nR_sol_val, nP_sol_val] = flowCalculator_counter_multi(xR_sol_val, ...
        xP_sol_val, feed_val_it, geometry, permeances, conditions);

    endpoints_R(i,:) = sol_val_R;
    endpoints_P(i,:) = sol_val_P;

    stage_cuts_val(i) = nP_sol_val(1,end);
end


figure
subplot(1,2,1)
hold on
plot(stage_cuts_val, endpoints_R, '-square', 'MarkerFaceColor','auto');
xlabel("Stage cut")
ylabel("x_R at outlet")
ylim([0,1])
legend("H2", "CO2", "CH4", "C2H6");
grid on
hold off

subplot(1,2,2)
hold off
plot(stage_cuts_val, endpoints_P, '-square','MarkerFaceColor','auto');
xlabel("Stage cut")
ylabel("x_P at outlet")
ylim([0,1])
legend("H2", "CO2", "CH4", "C2H6");
grid on
hold off

% %=======================================================================

%SENSITIVITY ANALYSIS - checking recovery, purity and stage_cut

N_list = ([50,100,200,400]);
% N_list = ([10,20,40,80,160]);
options = optimset('Display','off');

rec = []; 
pur = [];
sc = [];
time = [0,100];

for i=1:numel(N_list)
    idx = N_list(i);

    xR_H2_guess = xR_H2_F_SS*ones(1,idx);
    xR_CO2_guess = xR_CO2_F_SS*ones(1,idx);
    xR_CH4_guess = xR_CH4_F_SS*ones(1,idx);
    xR_C2H6_guess = xR_C2H6_F_SS*ones(1,idx);

    xP_H2_guess = xP_H2_F_SS*ones(1,idx);
    xP_CO2_guess = xP_CO2_F_SS*ones(1,idx);
    xP_CH4_guess = xP_CH4_F_SS*ones(1,idx);
    xP_C2H6_guess = xP_C2H6_F_SS*ones(1,idx);

    time_val =  dimensionlessTime_counter(tspan, feed, idx, ...
        geometry, conditions);

    y_guess = [xR_H2_guess(:); xR_CO2_guess(:); xR_CH4_guess(:); xR_C2H6_guess(:);
        xP_H2_guess(:); xP_CO2_guess(:); xP_CH4_guess(:); xP_C2H6_guess(:)];

    % inital conditions
    init = fsolve(@(y) model_SS_counter_multi(y,idx,feed_SS, xR_F_SS, ...
        xP_F_SS, permeances, geometry, ...
        conditions_SS), y_guess,options);

    % solver
    solvv = ode15s(@(t,y) model_counter_multi(t,y,idx,feed,xR_F, xP_F, ...
        permeances, geometry, ...
        conditions), time_val, init);

    xR_H2_sol = solvv.y(1:idx,:);
    xR_CO2_sol = solvv.y(idx+1:2*idx,:);
    xR_CH4_sol = solvv.y(2*idx+1:3*idx,:);
    xR_C2H6_sol = solvv.y(3*idx+1:4*idx,:);

    xP_H2_sol = solvv.y(4*idx+1:5*idx,:);
    xP_CO2_sol = solvv.y(5*idx+1:6*idx,:);
    xP_CH4_sol = solvv.y(6*idx+1:7*idx,:);
    xP_C2H6_sol = solvv.y(7*idx+1:8*idx,:);

    xR_sol = [xR_H2_sol; xR_CO2_sol; xR_CH4_sol; xR_C2H6_sol];
    xP_sol = [xP_H2_sol; xP_CO2_sol; xP_CH4_sol; xP_C2H6_sol];

    % calculating stream profile
    [nR_sol, nP_sol] = flowCalculator_counter_multi(xR_sol, xP_sol, ...
        feed, geometry, permeances, conditions);

    rec = [rec; nP_sol(1,end)*xP_CO2_sol(end,end)/xR_CO2_F];
    pur = [pur; xP_CO2_sol(end,end)];
    sc = [sc; nP_sol(1,end)];

end


figure
subplot(1,3,1)
plot(N_list, rec)
xlabel("N components")
ylabel("%CO2 recoveries")
grid on

subplot(1,3,2)
plot(N_list, pur)
xlabel("N components")
ylabel("purities")
grid on


subplot(1,3,3)
plot(N_list, sc)
xlabel("N components")
ylabel("stage-cuts")
grid on

%============================================

% DIFFERENCES
rec_inf = 2*rec(end) - rec(end-1);
pur_inf = 2*pur(end) - pur(end-1);
sc_inf = 2*sc(end) - sc(end-1);

rec_diff = [];
pur_diff = [];
sc_diff = [];

for i=1:numel(rec)
    rec_diff = [rec_diff, abs(rec(i)-rec_inf)/rec_inf];
    pur_diff = [pur_diff, abs(pur(i)-pur_inf)/pur_inf];
    sc_diff = [sc_diff, abs(sc(i)-sc_inf)/sc_inf];
end


rec_diff;
pur_diff;
sc_diff;

figure
subplot(1,3,1)
loglog(N_list(1:end-1), rec_diff(1:end-1))
hold on
loglog(N_list(1:end-1), rec_diff(1)./N_list(1:end-1))
xlabel("N components")
ylabel("%CO2 recoveries")
grid on
hold off


subplot(1,3,2)
loglog(N_list(1:end-1), pur_diff(1:end-1))
hold on
loglog(N_list(1:end-1), pur_diff(1)./N_list(1:end-1))
xlabel("N components")
ylabel("purities")
grid on
hold off


subplot(1,3,3)
loglog(N_list(1:end-1), sc_diff(1:end-1))
hold on
loglog(N_list(1:end-1), sc_diff(1)./N_list(1:end-1))
xlabel("N components")
ylabel("stage-cuts")
grid on
hold off

