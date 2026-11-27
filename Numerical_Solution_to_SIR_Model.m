% Define parameters
beta = 0.3;   % Infection rate
gamma = 0.1;  % Recovery rate
h =3.0;     % Step size
days  = 100;   % Total simulation time

% Initial conditions
S0 = 990; 
I0 = 10; 
R0 = 0;
N = S0 + I0; % Total population
% Time vector
t = 0:h:days; % Gives a vector from t0 : tn
num_steps = length(t); % Number of iterations (n)
tgrid = t;             % Copy of the time grid used by every method and by ode45

% Setting initial vectors S, I ,R to be all zeros so that we update them
% over time 
Se = zeros(1, num_steps);
Ie = zeros(1, num_steps);
Re= zeros(1, num_steps);

% Set initial values
Se(1) = S0;
Ie(1) = I0;
Re(1) = R0;

% Euler's method to solve the SIR model
for n = 1:num_steps-1
    dS = -beta * Se(n) * Ie(n) / N;
    dI = (beta * Se(n) * Ie(n) / N) - (gamma * Ie(n));
    dR = gamma * Ie(n);
    
    % Update values using Euler's method
    Se(n+1) = Se(n) + h * dS;
    Ie(n+1) = Ie(n) + h * dI;
    Re(n+1) = Re(n) + h * dR;
end
% Initialize state vectors
Sr = zeros(1, num_steps);
Ir = zeros(1, num_steps);
Rr = zeros(1, num_steps);

% Set initial values
Sr(1) = S0;
Ir(1) = I0;
Rr(1) = R0;

% Define the SIR model equations
fS = @(S, I) -beta * S * I / N;
fI = @(S, I) (beta * S * I / N) - (gamma * I);
fR = @(I) gamma * I;

% Runge-Kutta 4th order method
for n = 1:num_steps-1
    % Compute k1
    k1S = fS(Sr(n), Ir(n));
    k1I = fI(Sr(n), Ir(n));
    k1R = fR(Ir(n));
    
    % Compute k2
    k2S = fS(Sr(n) + (h/2) * k1S, Ir(n) + (h/2) * k1I);
    k2I = fI(Sr(n) + (h/2) * k1S, Ir(n) + (h/2) * k1I);
    k2R = fR(Ir(n) + (h/2) * k1I);
    
    % Compute k3
    k3S = fS(Sr(n) + (h/2) * k2S, Ir(n) + (h/2) * k2I);
    k3I = fI(Sr(n) + (h/2) * k2S, Ir(n) + (h/2) * k2I);
    k3R = fR(Ir(n) + (h/2) * k2I);
    
    % Compute k4
    k4S = fS(Sr(n) + h * k3S, Ir(n) + h * k3I);
    k4I = fI(Sr(n) + h * k3S, Ir(n) + h * k3I);
    k4R = fR(Ir(n) + h * k3I);
    
    % Update values using RK4 formula
    Sr(n+1) = Sr(n) + (h/6) * (k1S + 2*k2S + 2*k3S + k4S);
    Ir(n+1) = Ir(n) + (h/6) * (k1I + 2*k2I + 2*k3I + k4I);
    Rr(n+1) = Rr(n) + (h/6) * (k1R + 2*k2R + 2*k3R + k4R);
end

% ---------------------------------------------------------------------
% State-vector form of the SIR system, y = [S; I; R]
% (used for the Runge-Kutta 2nd and 6th order methods below)
% ---------------------------------------------------------------------
f = @(y) [ -beta * y(1) * y(2) / N; ...
            beta * y(1) * y(2) / N - gamma * y(2); ...
            gamma * y(2) ];

% ---------------------------------------------------------------------
% Runge-Kutta 2nd order method (Heun's method / improved Euler)
%   k1 = f(X_n)
%   k2 = f(X_n + h*k1)
%   X_{n+1} = X_n + (h/2)*(k1 + k2)
% ---------------------------------------------------------------------
X2 = zeros(3, num_steps);
X2(:,1) = [S0; I0; R0];

for n = 1:num_steps-1
    k1 = f(X2(:,n));
    k2 = f(X2(:,n) + h * k1);
    X2(:,n+1) = X2(:,n) + (h/2) * (k1 + k2);
end

S2 = X2(1,:);
I2 = X2(2,:);
R2 = X2(3,:);

% ---------------------------------------------------------------------
% Runge-Kutta 6th order method (Butcher's 7-stage, 6th order scheme)
%   k_s = f(X_n + h * sum_j a(s,j)*k_j),   s = 1,...,7
%   X_{n+1} = X_n + h * sum_s b6(s)*k_s
% ---------------------------------------------------------------------
a = zeros(7,7);                          % Runge-Kutta matrix
a(2,1)   = 1/3;
a(3,2)   = 2/3;
a(4,1:3) = [1/12,  1/3,  -1/12];
a(5,1:4) = [-1/16, 9/8,  -3/16, -3/8];
a(6,2:5) = [9/8,  -3/8,  -3/4,   1/2];
a(7,1:6) = [9/44, -9/11, 63/44, 18/11, 0, -16/11];
b6 = [11/120, 0, 27/40, 27/40, -4/15, -4/15, 11/120];   % Weights

X6 = zeros(3, num_steps);
X6(:,1) = [S0; I0; R0];
K = zeros(3,7);                          % Stage values k1,...,k7 (columns)

for n = 1:num_steps-1
    for s = 1:7
        K(:,s) = f(X6(:,n) + h * K(:,1:s-1) * a(s,1:s-1)');
    end
    X6(:,n+1) = X6(:,n) + h * K * b6';
end

S6 = X6(1,:);
I6 = X6(2,:);
R6 = X6(3,:);

% =====================================================================
% ode45 REFERENCE SOLUTION
% ode45 with very tight tolerances is treated as the "exact" solution.
% (With MATLAB's default tolerances ode45 is not accurate enough to judge
%  RK4 or RK6, so RelTol and AbsTol are tightened here.)
% =====================================================================
y0 = [S0; I0; R0];
sir_model = @(t, y) [-beta * y(1) * y(2) / N;                          % dS/dt
                      beta * y(1) * y(2) / N - gamma * y(2);           % dI/dt
                      gamma * y(2)];                                   % dR/dt
opts = odeset('RelTol', 1e-10, 'AbsTol', 1e-10);

% (a) ode45 at the SAME time points as the numerical methods (for errors)
[~, yref] = ode45(sir_model, tgrid, y0, opts);
yref = yref';                         % 3 x num_steps; rows are S, I, R

% (b) ode45 on a fine grid (for smooth curves and the true peak)
tfine = linspace(0, days, 2001);
[~, yfine] = ode45(sir_model, tfine, y0, opts);
yfine = yfine';

% State vectors of the numerical methods
Xe = [Se; Ie; Re];                    % Euler
Xr = [Sr; Ir; Rr];                    % RK4
names = {'Euler', 'RK2', 'RK4', 'RK6'};
Xall  = {Xe, X2, Xr, X6};

% Display the vectors
disp('time vector :')
disp(tgrid)
disp('ode45 reference: Susceptible, Infected, Recovered (rows):');
disp(yref);
disp('Euler method X (rows S, I, R):');
disp(Xe);
disp('Runge-Kutta 2nd order X (rows S, I, R):');
disp(X2);
disp('Runge-Kutta 4th order X (rows S, I, R):');
disp(Xr);
disp('Runge-Kutta 6th order X (rows S, I, R):');
disp(X6);

% =====================================================================
% KEY QUANTITIES OF THE OUTBREAK (from the ode45 solution)
% =====================================================================
[pk_ref, idx_ref] = max(yfine(2,:));  % Peak number infected
day_ref = tfine(idx_ref);             % Day on which the peak occurs
tend = tgrid(end);

after = find(yfine(2,:) < I0 & tfine > day_ref, 1);  % Infection back below its starting level
if isempty(after)
    day_end = NaN;
else
    day_end = tfine(after);
end

fprintf('\n=== ode45 reference solution (RelTol = AbsTol = 1e-10) ===\n');
fprintf('beta/gamma (basic reproduction number)  : %.2f\n', beta/gamma);
fprintf('Peak number infected                    : %.2f people (%.1f%% of N)\n', pk_ref, 100*pk_ref/N);
fprintf('Day of the peak                         : %.2f\n', day_ref);
fprintf('Day infection falls below I(0) = %g    : %.2f\n', I0, day_end);
fprintf('Susceptible at day %g                  : %.2f\n', tend, yref(1,end));
fprintf('Recovered at day %g                    : %.2f\n', tend, yref(3,end));
fprintf('Total ever infected by day %g (N - S)  : %.2f (%.1f%% of N)\n', tend, N - yref(1,end), 100*(N - yref(1,end))/N);

% =====================================================================
% COMPARISON OF EACH METHOD WITH ode45
% Peak values and days for the methods are read from the points of the
% time grid, so the peak day can only be a multiple of h.
% =====================================================================
fprintf('\nh = %.2f.  Errors are (method - ode45).\n', h);
fprintf('%-7s %9s %9s %10s %9s %12s %12s %9s %9s\n', ...
    'Method', 'PeakI', 'PeakDay', 'PeakErr', 'DayErr', 'MaxAbsErr', 'RMSErr', 'S(end)', 'R(end)');
fprintf('%-7s %9.2f %9.2f %10s %9s %12s %12s %9.2f %9.2f\n', ...
    'ode45', pk_ref, day_ref, '-', '-', '-', '-', yref(1,end), yref(3,end));

errT = zeros(4, num_steps);           % Error at every time point, for plotting
for m = 1:4
    X = Xall{m};
    [pk, idx] = max(X(2,:));
    E = X - yref;
    errT(m,:) = max(abs(E), [], 1);   % Largest error over S, I, R at each time
    fprintf('%-7s %9.2f %9g %10.2f %9.2f %12.3e %12.3e %9.2f %9.2f\n', ...
        names{m}, pk, tgrid(idx), pk - pk_ref, tgrid(idx) - day_ref, ...
        max(abs(E(:))), sqrt(mean(E(:).^2)), X(1,end), X(3,end));
end

% =====================================================================
% PLOTS
% =====================================================================
% Figure 1: the infected class, all methods against ode45
figure;
plot(tfine, yfine(2,:), 'k-', 'LineWidth', 2.5); hold on;
plot(tgrid, Ie, 'r-o', 'LineWidth', 1.2, 'MarkerSize', 4);
plot(tgrid, I2, 'm-s', 'LineWidth', 1.2, 'MarkerSize', 4);
plot(tgrid, Ir, 'b-^', 'LineWidth', 1.2, 'MarkerSize', 4);
plot(tgrid, I6, 'g-d', 'LineWidth', 1.2, 'MarkerSize', 4);
plot(day_ref, pk_ref, 'kp', 'MarkerSize', 14, 'MarkerFaceColor', 'y');
xlabel('Time (days)');
ylabel('Number infected');
title(sprintf('Infected class: numerical methods against ode45 (h = %.1f)', h));
legend('ode45 (reference)', 'Euler', 'RK2', 'RK4', 'RK6', 'Peak (ode45)', 'Location', 'best');
grid on;

% Figure 2: S, I and R for each method (markers) over the ode45 solution (lines)
figure;
for m = 1:4
    subplot(2, 2, m);
    plot(tfine, yfine(1,:), 'b-', tfine, yfine(2,:), 'r-', tfine, yfine(3,:), 'g-', 'LineWidth', 2);
    hold on;
    X = Xall{m};
    plot(tgrid, X(1,:), 'bo', tgrid, X(2,:), 'ro', tgrid, X(3,:), 'go', 'MarkerSize', 4);
    title(names{m});
    xlabel('Time (days)');
    ylabel('Population');
    grid on;
    if m == 1
        legend('S (ode45)', 'I (ode45)', 'R (ode45)', 'S', 'I', 'R', 'Location', 'best');
    end
end

% Figure 3: error against ode45 over time (log scale)
figure;
semilogy(tgrid(2:end), errT(1,2:end), 'r-o', 'LineWidth', 1.2); hold on;
semilogy(tgrid(2:end), errT(2,2:end), 'm-s', 'LineWidth', 1.2);
semilogy(tgrid(2:end), errT(3,2:end), 'b-^', 'LineWidth', 1.2);
semilogy(tgrid(2:end), errT(4,2:end), 'g-d', 'LineWidth', 1.2);
xlabel('Time (days)');
ylabel('Largest error over S, I, R');
title(sprintf('Error of each method against ode45 (h = %.1f)', h));
legend('Euler', 'RK2', 'RK4', 'RK6', 'Location', 'best');
grid on


% Figure 4: whole SIR solution, ode45 (lines) with every numerical method (markers)
figure; hold on;
cols = {'b', 'r', 'g'};               % S, I, R
mk   = {'o', 's', '^', 'd'};          % Euler, RK2, RK4, RK6

% ode45 reference curves
for c = 1:3
    plot(tfine, yfine(c,:), '-', 'Color', cols{c}, 'LineWidth', 2.5, 'HandleVisibility', 'off');
end

% Numerical methods: same colour per compartment, different marker per method
for m = 1:4
    X = Xall{m};
    for c = 1:3
        plot(tgrid, X(c,:), 'LineStyle', 'none', 'Marker', mk{m}, ...
             'Color', cols{c}, 'MarkerSize', 5, 'HandleVisibility', 'off');
    end
end

% Peak of I from ode45
plot(day_ref, pk_ref, 'kp', 'MarkerSize', 14, 'MarkerFaceColor', 'y', 'HandleVisibility', 'off');

% Legend entries (dummy handles so the legend stays short)
hS = plot(NaN, NaN, 'b-', 'LineWidth', 2.5);
hI = plot(NaN, NaN, 'r-', 'LineWidth', 2.5);
hR = plot(NaN, NaN, 'g-', 'LineWidth', 2.5);
hm = gobjects(1,4);
for m = 1:4
    hm(m) = plot(NaN, NaN, 'LineStyle', 'none', 'Marker', mk{m}, 'Color', 'k', 'MarkerSize', 5);
end
hP = plot(NaN, NaN, 'kp', 'MarkerSize', 14, 'MarkerFaceColor', 'y');
legend([hS hI hR hm hP], ...
       {'S (ode45)', 'I (ode45)', 'R (ode45)', 'Euler', 'RK2', 'RK4', 'RK6', 'Peak of I (ode45)'}, ...
       'Location', 'best');

xlabel('Time (days)');
ylabel('Population');
title(sprintf('Complete SIR solution: all methods vs ode45 (h = %.1f)', h));
grid on;

% =====================================================================
% ANALYSIS: SUSCEPTIBLE AND RECOVERED CLASSES
% =====================================================================
Sf = yfine(1,:);  If = yfine(2,:);  Rf = yfine(3,:);   % ode45, fine grid
R0num = beta/gamma;                  % basic reproduction number
Sth   = N*gamma/beta;                % S at which dI/dt = 0 (herd immunity level)

% First time a condition is met (NaN if it never happens)
first_t = @(cond) [tfine(find(cond, 1)), NaN];
t_S_half = first_t(Sf <= 0.5*N);   t_S_half = t_S_half(1);
t_R_half = first_t(Rf >= 0.5*N);   t_R_half = t_R_half(1);
t_Sth    = first_t(Sf <= Sth);     t_Sth    = t_Sth(1);

% Rates of change
rateS = beta * Sf .* If / N;         % speed at which S is lost (= new infections)
rateR = gamma * If;                  % speed at which R grows
[maxS, iS] = max(rateS);
[maxR, iR] = max(rateR);

% Final size from the exact relation S_inf = S0*exp(-(beta/(gamma*N))*(N - S_inf - R0))
g    = @(s) s - S0*exp(-(beta/(gamma*N)) * (N - s - R0));
Sinf = fzero(g, [1e-9, S0]);
Rinf = N - Sinf;                     % everyone not left susceptible has recovered

% Consistency check: R(t) - R(0) should equal gamma * integral of I dt
R_from_I = R0 + gamma * trapz(tfine, If);

fprintf('\n=== Susceptible and Recovered classes (ode45 reference) ===\n');
fprintf('R0 = beta/gamma                          : %.2f\n', R0num);
fprintf('Herd immunity level S* = N*gamma/beta    : %.2f\n', Sth);
fprintf('Day S drops below S* (= day of I peak)   : %.2f  (I peak day: %.2f)\n', t_Sth, day_ref);
fprintf('Day S falls to 50%% of N                  : %.2f\n', t_S_half);
fprintf('Day R rises to 50%% of N                  : %.2f\n', t_R_half);
fprintf('Fastest loss of S                        : %.2f people/day on day %.2f\n', maxS, tfine(iS));
fprintf('Fastest growth of R (= gamma*peak I)     : %.2f people/day on day %.2f\n', maxR, tfine(iR));
fprintf('S at day %g (ode45)                      : %.2f\n', tend, yref(1,end));
fprintf('S(inf) from final-size equation          : %.2f\n', Sinf);
fprintf('R at day %g (ode45)                      : %.2f\n', tend, yref(3,end));
fprintf('R(inf) = N - S(inf)                      : %.2f\n', Rinf);
fprintf('Never infected at day %g                 : %.1f%% of N\n', tend, 100*yref(1,end)/N);
fprintf('R(end) from R0 + gamma*int(I)dt          : %.2f\n', R_from_I);

fprintf('\nErrors against ode45 for S and R (h = %.2f)\n', h);
fprintf('%-7s %12s %12s %12s %12s\n', 'Method', 'MaxAbsErr_S', 'MaxAbsErr_R', 'Err_S(end)', 'Err_R(end)');
for m = 1:4
    X  = Xall{m};
    ES = X(1,:) - yref(1,:);
    ER = X(3,:) - yref(3,:);
    fprintf('%-7s %12.3e %12.3e %12.3e %12.3e\n', names{m}, ...
        max(abs(ES)), max(abs(ER)), ES(end), ER(end));
end

% Figure 5: Susceptible and Recovered classes, all methods against ode45
figure;
mk  = {'o', 's', '^', 'd'};
mcl = {'r', 'm', 'b', [0 0.6 0]};    % one colour per method

subplot(1,2,1); hold on;
plot(tfine, Sf, 'k-', 'LineWidth', 2.5);
for m = 1:4
    plot(tgrid, Xall{m}(1,:), 'LineStyle', 'none', 'Marker', mk{m}, ...
         'Color', mcl{m}, 'MarkerSize', 5);
end
plot([0 days], [Sth Sth], 'k--', 'LineWidth', 1);
plot(t_Sth, Sth, 'kp', 'MarkerSize', 12, 'MarkerFaceColor', 'y');
xlabel('Time (days)'); ylabel('Susceptible');
title('Susceptible class S(t)');
legend('ode45', 'Euler', 'RK2', 'RK4', 'RK6', 'S* = N\gamma/\beta', 'S = S* (I peaks)', ...
       'Location', 'best');
grid on;

subplot(1,2,2); hold on;
plot(tfine, Rf, 'k-', 'LineWidth', 2.5);
for m = 1:4
    plot(tgrid, Xall{m}(3,:), 'LineStyle', 'none', 'Marker', mk{m}, ...
         'Color', mcl{m}, 'MarkerSize', 5);
end
plot([0 days], [Rinf Rinf], 'k--', 'LineWidth', 1);
xlabel('Time (days)'); ylabel('Recovered');
title('Recovered class R(t)');
legend('ode45', 'Euler', 'RK2', 'RK4', 'RK6', 'R(\infty) = N - S(\infty)', ...
       'Location', 'best');
grid on;