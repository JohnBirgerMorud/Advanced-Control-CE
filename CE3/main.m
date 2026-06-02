%% Load data
data = load("data_position.mat");
Ts = data.Ts;

y1 = data.data{1}.y;
u1 = data.data{1}.u;

y2 = data.data{2}.y;
u2 = data.data{2}.u;

y3 = data.data{3}.y;
u3 = data.data{3}.u;


%% Process data

Gf_1 = getNonParametricModel(y1,u1, Ts);
Gf_2 = getNonParametricModel(y2,u2, Ts);
Gf_3 = getNonParametricModel(y3,u3, Ts);
[parametric_1, G_der1] = getParametricModel(y1,u1, Ts);
[parametric_2, G_der2] = getParametricModel(y2,u2, Ts);
[parametric_3, G_der3] = getParametricModel(y3,u3, Ts);

%% Frequency domain uncertainty - non-parametric models
freqs = ( pi /4096: pi /4096: pi ) / Ts;
opts = nyquistoptions;
opts.ConfidenceRegionDisplaySpacing = 3;
opts.ShowFullContour = 'off';
% Non - parametric models
figure() ;
nyquistplot(Gf_1 , freqs , opts, 'sd', 2.45);
%% Frequency domain uncertainty - parametric models
opts = nyquistoptions ;
opts.ConfidenceRegionDisplaySpacing = 3;
opts.ShowFullContour = 'off';

figure() ;
nyquistplot (G_der1, freqs, opts, 'sd', 2.45) ;


%% Compute weighting filter - W2 that bounds relative errors
Gmm = stack(1, parametric_1, parametric_2, parametric_3); 
G_nom = (parametric_1 + parametric_2 + parametric_3) / 3;
% [Gu ,info] = ucover(Gmm, G_nom, 2);  % optional, manual W2 used below
% W2opt = info.W1opt;

%%
%% Manual W2 design and scaling

s = tf('s');

k  = 10^(-10/20);   % -10 dB low-frequency gain
wz = 1;
wp = 1000;

W2s = k*(s/wz + 1)/(s/wp + 1);
W2ss = ss(c2d(W2s, Ts, 'tustin'));

% Frequency grid
w = logspace(-1, log10(pi/Ts), 2000);

% Recompute relative errors
rel_1 = minreal((parametric_1 - G_nom)/G_nom);
rel_2 = minreal((parametric_2 - G_nom)/G_nom);
rel_3 = minreal((parametric_3 - G_nom)/G_nom);

% Magnitudes before scaling
rel1_mag = squeeze(abs(freqresp(rel_1, w)));
rel2_mag = squeeze(abs(freqresp(rel_2, w)));
rel3_mag = squeeze(abs(freqresp(rel_3, w)));

rel_max = max([rel1_mag(:), rel2_mag(:), rel3_mag(:)], [], 2);

W2_mag = squeeze(abs(freqresp(W2ss, w)));

% Compute required scale based on current W2ss
scale = 1.1 * max(rel_max ./ W2_mag(:));

% Apply scaling
W2ss = scale * W2ss;

% Check again after scaling
W2_mag = squeeze(abs(freqresp(W2ss, w)));
max_violation = max(rel_max - W2_mag(:));

fprintf('Scale factor = %.4f\n', scale);
fprintf('Maximum violation = %.4e\n', max_violation);

figure;
bodemag(rel_1, rel_2, rel_3, W2ss, w);
grid on;
legend('rel 1', 'rel 2', 'rel 3', 'W_2');
title('Multiplicative uncertainty bound');

%% 
model_order = 6;
G_c = d2c(ssest(Gf_3, model_order, 'Ts',Ts));
[A,B,C,D] = ssdata (G_c);

%% 2.2 H2 state feedback input disturbance optimization
yalmip('clear')
n = size(A,1);
m = size(B,2);
L = sdpvar(n, n, 'symmetric');
Y = sdpvar(m, n, 'full');
Z = sdpvar(m, m,'symmetric');

obj = trace(C*L*C') + trace(Z);
epsilon = 1e-06;
lmi1 = A*L + L*A' - B*Y - Y'*B' + B*B';
lmi = [
    L >= epsilon*eye(n), ...
    lmi1 <= -epsilon*eye(n), ...
    [Z Y; Y' L] >= epsilon*eye(m+n)
];

options = sdpsettings('solver','mosek');

sol = optimize(lmi,obj,options);

Lval = value(L);
Yval = value(Y);

K_sdp = Yval / Lval;

%% 2.2.5 Step response
A_cl_sdp = A - B*K_sdp;
[num, den] = ss2tf(A_cl_sdp, B, C, D);
G_yv_sdp = tf(num, den);

[y, t] = step(G_yv_sdp);
v = ones(size(t));
plotForReport(t, [y, v], 'Time [s]', 'Output', ["y(t)", "v(t)"], ...
    'LineWidth', 2);

%% 2.2.6 LQR
Q = C'*C;
R = eye(m,m);
[K_lqr,S,P] = lqr(A,B,Q,R);

A_cl_lqr = A-B*K_lqr;
[num, den] = ss2tf(A_cl_lqr, B, C, D);
G_yv_lqr = tf(num,den);

%% 2.3 H-inf control with output feedback

s = tf('s');
Ts = 0.002;

m = 0.5;
wb = 2.5;
k = 0.95;
eps = 1e-4;
W1_inv = (k*s + eps)/(m*(s+wb));
W1s = inv(W1_inv);
w = logspace(-1, log10(pi/Ts), 2000);
bodemag(W1s, W2ss, w);

W1z = c2d(W1s, Ts, 'tustin');
W1z = ss(W1z);

figure;
bodemag(W1z, W2ss, w);
grid on;
legend('W_1', 'W_2');
title('Necessary condition for robust performance');

[K, CL, gamma] = mixsyn(G_nom, W1z, [], W2ss);

%% 2.3 plots 
S = feedback(1, G_nom*K);
T = feedback(G_nom*K, 1);
U = feedback(K,G_nom);

[y_r,t] = step(T); % step response of closed loop system
t_plot = [-Ts; t];
y_r = [y_r(1); y_r];
r_step = ones(size(t, 1), 1);
r_step = [0; r_step];

plotForReport(t_plot, [y_r, r_step], 'Time [s]', 'Output', ["y(t)", "r(t)"], ...
    'LineWidth', 2);

W1_inv = inv(W1z);
W2_inv = inv(W2ss);


w = logspace(-1, 3, 1000);   % 0.1 to 1000 rad/s
bodeValidationPlotForReport( ...
    {S, W1_inv}, ...
    {T, W2_inv}, ...
    {U}, ...
    w, ...
    "Sensitivity Validation", ...
    {"S", "W_1^{-1}"}, ...
    {"T", "W_2^{-1}"}, ...
    {"U"} ...
);
%% 2.3 Saturation U - W3
max_input = 5;
W3 = ss(tf(1/max_input, 1, Ts)); 
[K, CL, gamma] = mixsyn(G_nom, W1z, W3, W2ss);

S = feedback(1, G_nom*K);
T = feedback(G_nom*K, 1);
U = feedback(K,G_nom);

[y_r,t] = step(T); % step response of closed loop system
t_plot = [-Ts; t];
y_r = [y_r(1); y_r];
r_step = ones(size(t, 1), 1);
r_step = [0; r_step];

plotForReport(t_plot, [y_r, r_step], 'Time [s]', 'Output', ["y(t)", "r(t)"], ...
    'LineWidth', 2);

W3_inv = inv(W3);
bodeValidationPlotForReport( ...
    {S, W1_inv}, ...
    {T, W2_inv}, ...
    {U, W3_inv}, ...
    w, ...
    "Sensitivity Validation", ...
    {"S", "W_1^{-1}"}, ...
    {"T", "W_2^{-1}"}, ...
    {"U", "W_3^{-1}"} ...
);

%% Pole zero cancelations
%% Try minreal with tolerance

tol = 1e-3;

K_min_ss  = minreal(K, tol);
K_min_zpk = minreal(zpk(K), tol);
K_min_tf  = minreal(tf(K), tol);

fprintf('Original order: %d\n', order(K));
fprintf('minreal ss order: %d\n', order(K_min_ss));
fprintf('minreal zpk order: %d\n', order(K_min_zpk));
fprintf('minreal tf order: %d\n', order(K_min_tf));


%% Controller order reduction using reducespec

R = reducespec(K, 'balanced');
R = process(R);

% Plot Hankel singular values / approximation error
figure;
view(R);
title('Balanced truncation reduction data for controller K');

% Reduce to selected orders
orders = [1 3 5 10 15 20 25 30];

fprintf('\n%-8s %-10s %-12s %-12s %-12s\n', ...
    'Order', 'Stable', '||W1S||inf', '||W2T||inf', '||W3U||inf');
fprintf('%s\n', repmat('-',1,60));

for r = orders
    K_red = getrom(R, 'Order', r);

    S_red = feedback(1, G_nom*K_red);
    T_red = feedback(G_nom*K_red, 1);
    U_red = feedback(K_red, G_nom);

    nW1S = norm(W1z*S_red, Inf);
    nW2T = norm(W2ss*T_red, Inf);
    nW3U = norm(W3*U_red, Inf);

    stable_all = isstable(S_red) && isstable(T_red) && isstable(U_red);

    fprintf('%-8d %-10d %-12.4f %-12.4f %-12.4f\n', ...
        r, stable_all, nW1S, nW2T, nW3U);
end

%% Performance of reduced order 15

K_red15 = getrom(R, 'Order', 15);

S_red15 = feedback(1, G_nom*K_red15);
T_red15 = feedback(G_nom*K_red15, 1);
U_red15 = feedback(K_red15, G_nom);

% Step response of reduced closed-loop system
[y_r, t] = step(T_red15);
y_r = squeeze(y_r);

% Add artificial point before t = 0 to show reference step
t_plot = [-Ts; t];
y_plot = [y_r(1); y_r];

r_step = [0; ones(length(t), 1)];

plotForReport(t_plot, [y_plot, r_step], ...
    'Time [s]', ...
    'Output', ...
    ["y(t), order '15", "r(t)"], ...
    'LineWidth', 2);

%% Performace nominal models
S_nom = feedback(1, G_nom*K);
T_nom = feedback(G_nom*K, 1);

norm_W1S_nom = norm(W1z*S_nom, Inf);
norm_W2T_nom = norm(W2ss*T_nom, Inf);

stacked_nom = [W1z*S_nom;
               W2ss*T_nom];

norm_stacked_nom = norm(stacked_nom, Inf);

fprintf('Nominal ||[W1S; W2T]||_inf = %.4f\n', norm_stacked_nom);
fprintf('Nominal ||W1S||_inf       = %.4f\n', norm_W1S_nom);
fprintf('Nominal ||W2T||_inf       = %.4f\n', norm_W2T_nom);

models = {parametric_1, parametric_2, parametric_3};

fprintf('\n%-8s %-18s %-14s %-14s\n', ...
    'Model', '||[W1S;W2T]||inf', '||W1S||inf', '||W2T||inf');
fprintf('%s\n', repmat('-',1,60));

for i = 1:length(models)
    Gi = models{i};

    Si = feedback(1, Gi*K);
    Ti = feedback(Gi*K, 1);

    norm_W1S_i = norm(W1z*Si, Inf);
    norm_W2T_i = norm(W2ss*Ti, Inf);

    stacked_i = [W1z*Si;
                 W2ss*Ti];

    norm_stacked_i = norm(stacked_i, Inf);

    fprintf('%-8d %-18.4f %-14.4f %-14.4f\n', ...
        i, norm_stacked_i, norm_W1S_i, norm_W2T_i);
end

%% ========================================================================
%  2.4 Data-driven controller design
%  ========================================================================
addpath('datadriven');

% Frequency grid for the datadriven synthesis
omegas = unique([
    logspace(log10(0.4), log10(pi/Ts), 200), ...
    linspace(300, 400, 101), ...
    linspace(100, 1000, 101)
])';

% Relax W1 slightly for data-driven synthesis
s = tf('s');
m_dd = 0.5;
wb_dd = 1.2;
k_dd = 0.95;
eps_dd = 1e-4;
W1_inv_dd = (k_dd*s + eps_dd) / (m_dd*(s + wb_dd));
W1_dd = ss(c2d(inv(W1_inv_dd), Ts, 'tustin'));

% Stable low-gain initial controller (simple fallback strategy)
K_init_dd = tf(0.1, 1, Ts);
init_poles = pole(feedback(G_nom * K_init_dd, 1));
if any(abs(init_poles) >= 1)
    for k_gain = [0.05, 0.02, 0.01, 0.005, 0.001]
        K_init_dd = tf(k_gain, 1, Ts);
        init_poles = pole(feedback(G_nom * K_init_dd, 1));
        if all(abs(init_poles) < 1)
            break;
        end
    end
end

%% 2.4.1 Data-driven with multiplicative uncertainty
P_perf_dd = [W1_dd, -W1_dd*G_nom; tf(1, 1, Ts), -G_nom];
P_rs_dd   = [tf(0, 1, Ts), W2ss*G_nom; tf(1, 1, Ts), -G_nom];
P_perf_dd = mktito(P_perf_dd, 1, 1);
P_rs_dd = mktito(P_rs_dd, 1, 1);

Kobj_dd_mult = datadriven.Controller.SS(5, 1, 1, Ts);
Kobj_dd_mult.setinitial(K_init_dd);
synth_dd_mult = Synthesiser(Kobj_dd_mult);
synth_dd_mult.add_Hinf_objective(P_perf_dd, omegas);
synth_dd_mult.add_Hinf_constraint(P_rs_dd, omegas);
synth_dd_mult.ensure_controller_stability(omegas);

try
    out_dd_mult = synth_dd_mult.synthesise();
    K_dd_mult = out_dd_mult.Controller;
    synthesis_mult_ok = true;
catch
    K_dd_mult = K_init_dd;
    synthesis_mult_ok = false;
end

S_dd_mult = feedback(1, G_nom*K_dd_mult);
T_dd_mult = feedback(G_nom*K_dd_mult, 1);
U_dd_mult = feedback(K_dd_mult, G_nom);
fprintf('\n2.4.1 max|pole| = %.4f\n', max(abs(pole(T_dd_mult))));

%% 2.4.2 Data-driven with multimodel uncertainty
P_mm1 = mktito([W1_dd, -W1_dd*parametric_1; tf(1, 1, Ts), -parametric_1], 1, 1);
P_mm2 = mktito([W1_dd, -W1_dd*parametric_2; tf(1, 1, Ts), -parametric_2], 1, 1);
P_mm3 = mktito([W1_dd, -W1_dd*parametric_3; tf(1, 1, Ts), -parametric_3], 1, 1);
P_mm_all = stack(1, P_mm1, P_mm2, P_mm3);

Kobj_dd_mm = datadriven.Controller.SS(5, 1, 1, Ts);
Kobj_dd_mm.setinitial(K_init_dd);
synth_dd_mm = Synthesiser(Kobj_dd_mm);
synth_dd_mm.add_Hinf_objective(P_mm_all, omegas);
synth_dd_mm.ensure_controller_stability(omegas);

try
    out_dd_mm = synth_dd_mm.synthesise();
    K_dd_mm = out_dd_mm.Controller;
    synthesis_mm_ok = true;
catch
    K_dd_mm = K_init_dd;
    synthesis_mm_ok = false;
end

S_dd_mm = feedback(1, G_nom*K_dd_mm);
T_dd_mm = feedback(G_nom*K_dd_mm, 1);
U_dd_mm = feedback(K_dd_mm, G_nom);
fprintf('2.4.2 max|pole| = %.4f\n', max(abs(pole(T_dd_mm))));

% Validation plots
w_plot = logspace(log10(0.4), log10(pi/Ts), 500);
W1_inv_dd = inv(W1_dd);
W2_inv = inv(W2ss);

if synthesis_mult_ok
    [y_mult, t_mult] = step(T_dd_mult, 2);
    t_plot_mult = [-Ts; t_mult];
    y_plot_mult = [y_mult(1); y_mult];
    r_step_mult = [0; ones(length(t_mult), 1)];
    plotForReport(t_plot_mult, [y_plot_mult, r_step_mult], ...
        'Time [s]', 'Output', ["y(t)", "r(t)"], 'LineWidth', 2, ...
        'Title', '2.4.1 Data-driven (Multiplicative) Step');

    bodeValidationPlotForReport( ...
        {S_dd_mult, W1_inv_dd}, ...
        {T_dd_mult, W2_inv}, ...
        {U_dd_mult}, ...
        w_plot, ...
        '2.4.1 Data-driven (Multiplicative) Validation', ...
        {'S', 'W_1^{-1}'}, {'T', 'W_2^{-1}'}, {'U'} ...
    );
end

if synthesis_mm_ok
    T_mm1 = feedback(parametric_1 * K_dd_mm, 1);
    T_mm2 = feedback(parametric_2 * K_dd_mm, 1);
    T_mm3 = feedback(parametric_3 * K_dd_mm, 1);

    [y1_mm, t1_mm] = step(T_mm1, 2);
    [y2_mm, ~] = step(T_mm2, 2);
    [y3_mm, ~] = step(T_mm3, 2);
    plotForReport(t1_mm, [y1_mm, y2_mm, y3_mm, ones(size(t1_mm))], ...
        'Time [s]', 'Output', ["Plant 1", "Plant 2", "Plant 3", "r(t)"], ...
        'LineWidth', 2, 'Title', '2.4.2 Multimodel Step on All Plants');

    [y_mm, t_mm] = step(T_dd_mm, 2);
    plotForReport([-Ts; t_mm], [[y_mm(1); y_mm], [0; ones(length(t_mm), 1)]], ...
        'Time [s]', 'Output', ["y(t)", "r(t)"], 'LineWidth', 2, ...
        'Title', '2.4.2 Data-driven (Multimodel) Step');

    bodeValidationPlotForReport( ...
        {S_dd_mm, W1_inv_dd}, ...
        {T_dd_mm}, ...
        {U_dd_mm}, ...
        w_plot, ...
        '2.4.2 Data-driven (Multimodel) Validation', ...
        {'S', 'W_1^{-1}'}, {'T'}, {'U'} ...
    );
end

% Quick comparison (strict weights + relaxed weights)
fprintf('\n2.4 norms (strict W1z/W2ss):\n');
fprintf('DD mult: ||W1z*S||=%.4f, ||W2*T||=%.4f\n', norm(W1z*S_dd_mult, inf), norm(W2ss*T_dd_mult, inf));
fprintf('DD mm  : ||W1z*S||=%.4f, ||W2*T||=%.4f\n', norm(W1z*S_dd_mm, inf), norm(W2ss*T_dd_mm, inf));
fprintf('2.4 norms (optimized W1_dd):\n');
fprintf('DD mult: ||W1dd*S||=%.4f\n', norm(W1_dd*S_dd_mult, inf));
fprintf('DD mm  : ||W1dd*S||=%.4f\n', norm(W1_dd*S_dd_mm, inf));


%% ========================================================================
%  3.1 RST Controller
%  RST design and validation
%  ========================================================================

z = tf('z', Ts);
G_reduced = reduce(G_der2, 5) / (1 - z^-1);
[B, A] = tfdata(G_reduced, 'v');
A = A(:)'; B = B(:)';
if abs(A(1)) > 1e-10
    B = B / A(1);
    A = A / A(1);
end

% Dominant poles: 1%% overshoot, ~0.75 s settling target
fprintf('3.1 RST design\n');
OS = 0.01;
zeta_dom = -log(OS) / sqrt(pi^2 + log(OS)^2);
w_aux = [351, 745];
zeta_aux = [0.1, 0.1];
Ts_set = 0.75;
wn_dom = 4 / (zeta_dom * Ts_set);
for attempt = 1:20
    s_dom = -zeta_dom * wn_dom + 1i * wn_dom * sqrt(1 - zeta_dom^2);
    Pd = poly_from_z_poles(exp([s_dom, conj(s_dom)] * Ts));
    Pf = 1;
    for k = 1:length(w_aux)
        s_aux = -zeta_aux(k) * w_aux(k) + 1i * w_aux(k) * sqrt(1 - zeta_aux(k)^2);
        Pf = conv(Pf, poly_from_z_poles(exp([s_aux, conj(s_aux)] * Ts)));
    end
    P_spec = real(conv(Pd, Pf));
    if max(abs(roots(fliplr(P_spec)))) < 0.99
        break;
    end
    wn_dom = 0.95 * wn_dom;
end

% Integrator in S polynomial
Hs = [1, -1];
Hr = 1;
P = pad_P_to_min_degree(P_spec, A, B, Hr, Hs);
[nA_p, nB_p, nP_min] = bezout_orders(A, B, Hr, Hs);
fprintf('3.1 deg(A'')=%d, deg(B'')=%d, deg(P_min)=%d, deg(P)=%d\n', ...
    nA_p, nB_p, nP_min, length(P) - 1);

[R_rst, S_rst] = poleplace(B, A, Hr, Hs, P);
R_rst = real(R_rst);
S_rst = real(S_rst);

% Check pole placement
P_ach = polyadd(conv(A, S_rst), conv(B, R_rst));
z_ach = poles_from_P(P_ach);
fprintf('\n3.1 achieved poles: max|z|=%.4f (must be <1)\n', max(abs(z_ach)));
disp(sort(z_ach).');

% Tracking transfer
T_rst = sum(R_rst);
CL_rst = minreal(tf_zinv(conv(T_rst, B), P, Ts));
info_rst = stepinfo(CL_rst);
fprintf('3.1 step info: OS = %.2f %%, Ts = %.4f s\n', info_rst.Overshoot, info_rst.SettlingTime);

[y_rst, t_rst] = step(CL_rst);
plotForReport(t_rst, [y_rst, ones(size(t_rst))], 'Time [s]', 'Output', ...
    ["y(t)", "r(t)"], 'LineWidth', 2);

% Sensitivity and control effort
[S_rst_tf, U_rst] = rst_sens_tf(A, S_rst, R_rst, P, Ts);
mm_rst = modulus_margin(S_rst_tf);
norm_U_rst = norm(U_rst, inf);
fprintf('3.1 Mm = %.4f, ||S||_inf = %.2f dB, ||U||_inf = %.2f dB\n', ...
    mm_rst, 20*log10(norm(S_rst_tf, inf)), 20*log10(norm_U_rst));

% Optional Hr = 1 + q^-1 refinement
if mm_rst < 0.5 || norm_U_rst > 10^(-30/20)
    Hr = [1, 1];
    P = pad_P_to_min_degree(P_spec, A, B, Hr, Hs);
    [R_rst, S_rst] = poleplace(B, A, Hr, Hs, P);
    R_rst = real(R_rst); S_rst = real(S_rst);
    T_rst = sum(R_rst);
    CL_rst = minreal(tf_zinv(conv(T_rst, B), P, Ts));
    [S_rst_tf, U_rst] = rst_sens_tf(A, S_rst, R_rst, P, Ts);
    mm_rst = modulus_margin(S_rst_tf);
    norm_U_rst = norm(U_rst, inf);
    fprintf('3.1 with Hr = 1+q^-1: Mm = %.4f, ||U||_inf = %.2f dB\n', ...
        mm_rst, 20*log10(norm_U_rst));
    % Store baseline for section 3.2
    R_32 = R_rst; S_32 = S_rst; P_32 = P;
end

% If robustness is still weak, slow down dominant poles
if mm_rst < 0.5
    wn_base = wn_dom;
    for kslow = 1:4
        wn_try = wn_base * (0.85^kslow);
        s_dom = -zeta_dom * wn_try + 1i * wn_try * sqrt(1 - zeta_dom^2);
        Pd = poly_from_z_poles(exp([s_dom, conj(s_dom)] * Ts));
        Pf = 1;
        for k = 1:length(w_aux)
            s_aux = -zeta_aux(k) * w_aux(k) + 1i * w_aux(k) * sqrt(1 - zeta_aux(k)^2);
            Pf = conv(Pf, poly_from_z_poles(exp([s_aux, conj(s_aux)] * Ts)));
        end
        P_try = pad_P_to_min_degree(real(conv(Pd, Pf)), A, B, Hr, Hs);
        [R_try, S_try] = poleplace(B, A, Hr, Hs, P_try);
        [S_try_tf, U_try] = rst_sens_tf(A, real(S_try), real(R_try), P_try, Ts);
        mm_try = modulus_margin(S_try_tf);
        if mm_try > mm_rst
            P = P_try;
            R_rst = real(R_try);
            S_rst = real(S_try);
            S_rst_tf = S_try_tf;
            U_rst = U_try;
            mm_rst = mm_try;
            norm_U_rst = norm(U_rst, inf);
            CL_rst = minreal(tf_zinv(conv(sum(R_rst), B), P, Ts));
            info_rst = stepinfo(CL_rst);
            R_32 = R_rst; S_32 = S_rst; P_32 = P;
        end
    end
    fprintf('3.1 after pole slowdown: Mm = %.4f, ||U||_inf = %.2f dB\n', ...
        mm_rst, 20*log10(norm_U_rst));
end

K_rst = tf_zinv(R_rst, S_rst, Ts);
w_rst = logspace(-1, log10(pi/Ts), 500);
bodeValidationPlotForReport( ...
    {S_rst_tf}, ...
    {CL_rst}, ...
    {U_rst}, ...
    w_rst, ...
    '3.1 RST validation', ...
    {'$AS/P$'}, {'$T_{yr}$'}, {'$AR/P$'} ...
);


%% ========================================================================
%  3.2 RST Controller with Q-parameterisation
%  ========================================================================

% Start from the best 3.1 baseline available
if exist('R_32', 'var')
    R0 = R_32; S0 = S_32; P_cl = P_32;
else
    R0 = R_rst; S0 = S_rst; P_cl = P;
end
P_cl = real(P_cl(:)');

yalmip('clear');
W1_rst = W1z;
nQ = 6;
[S0_tf, U0_tf] = rst_sens_tf(A, S0, R0, P_cl, Ts);
norm_W1S0 = norm(W1_rst * S0_tf, inf);
fprintf('3.2 init: ||W1*S||=%.4f, ||U||=%.1f dB\n', norm_W1S0, 20 * log10(norm(U0_tf, inf)));

[R_q, S_q, gamma_q] = rst_qoptimize_search(B, A, R0, S0, P_cl, W1_rst, nQ, Ts);
try
    [R_sdp, S_sdp, g_sdp] = rst_qoptimize(B, A, R0, S0, P_cl, W1_rst, nQ, Ts);
    [~, U_sdp] = rst_sens_tf(A, S_sdp, R_sdp, P_cl, Ts);
    norm_W1S_sdp = norm(W1_rst * rst_sens_tf(A, S_sdp, R_sdp, P_cl, Ts), inf);
    if norm(U_sdp, inf) < norm(rst_sens_tf(A, S_q, R_q, P_cl, Ts), inf) && norm_W1S_sdp <= 1.01
        R_q = R_sdp; S_q = S_sdp; gamma_q = g_sdp;
    end
catch ME
    fprintf('3.2 SDP: %s\n', ME.message);
end

[S_q_tf, U_q] = rst_sens_tf(A, S_q, R_q, P_cl, Ts);
mm_q = modulus_margin(S_q_tf);
norm_U_q = norm(U_q, inf);
norm_W1S_q = norm(W1_rst * S_q_tf, inf);
T_q = sum(R_q);
CL_q = minreal(tf_zinv(conv(T_q, B), P_cl, Ts));
norm_W2T_q = norm(W2ss * CL_q, inf);

P_ach_q = polyadd(conv(A, S_q), conv(B, R_q));
fprintf('\n3.2 Q-opt: ||U||_inf = %.2f dB (gamma=%.4f), ||W1*S||_inf = %.4f, Mm = %.4f\n', ...
    20*log10(norm_U_q), gamma_q, norm_W1S_q, mm_q);
fprintf('3.2 Bezout consistency error = %.2e\n', ...
    norm(polyadd(P_ach_q, -P_cl)));
if norm_W1S_q > 1.05
    fprintf('3.2 warning: ||W1*S||_inf = %.2f > 1 (constraint not met for this start).\n', norm_W1S_q);
end

% Accept Q only if it improves and respects weighted constraints
if ~(norm_W1S_q <= 1.05 && norm_W2T_q <= 1.05 && norm_U_q <= norm_U_rst)
    fprintf('3.2: Q solution rejected, keep 3.1 controller as final.\n');
    R_q = R_rst;
    S_q = S_rst;
    [S_q_tf, U_q] = rst_sens_tf(A, S_q, R_q, P_cl, Ts);
    mm_q = modulus_margin(S_q_tf);
    norm_U_q = norm(U_q, inf);
    norm_W1S_q = norm(W1_rst * S_q_tf, inf);
    CL_q = CL_rst;
end

info_q = stepinfo(CL_q);

[y_q, t_q] = step(CL_q);
plotForReport(t_q, [y_q, ones(size(t_q))], 'Time [s]', 'Output', ...
    ["y(t) Q-opt", "r(t)"], 'LineWidth', 2);

% Compare baseline vs Q-optimised controllers
bodeValidationPlotForReport( ...
    {S_rst_tf, S_q_tf}, ...
    {CL_rst, CL_q}, ...
    {U_rst, U_q}, ...
    w_rst, ...
    '3.2 RST comparison', ...
    {'$S_{init}$', '$S_{Q}$'}, ...
    {'$T_{init}$', '$T_{Q}$'}, ...
    {'$U_{init}$', '$U_{Q}$'} ...
);

fprintf('3.2 step: init Ts = %.4f s, Q-opt Ts = %.4f s\n', ...
    info_rst.SettlingTime, info_q.SettlingTime);

% Robustness to multiplicative uncertainty
models = {parametric_1, parametric_2, parametric_3};
K_q = tf_zinv(R_q, S_q, Ts);
fprintf('\n3.2 robustness (||W2*T||_inf):\n');
for i = 1:length(models)
    T_init_i = feedback(models{i} * K_rst, 1);
    T_q_i = feedback(models{i} * K_q, 1);
    fprintf('  model %d: init = %.4f, Q-opt = %.4f\n', i, ...
        norm(W2ss * T_init_i, inf), norm(W2ss * T_q_i, inf));
end


%% Functions
function G = getNonParametricModel(y, u, Ts)
    Z = detrend (iddata (y , u , Ts , 'Period', 8191) ) ;
    freqs = ( pi /4096: pi /4096: pi ) / Ts;
    G = spa(Z , 8191 , freqs );
end

function [G_Par, G_derivative] = getParametricModel(y,u, Ts)
    y_derivative = lsim(1 - tf('z', Ts )^(-1),y);
    Z = detrend(iddata(y_derivative, u , Ts , 'Period', 8191)) ;
    z = tf('z', Ts );
    G_derivative = oe(Z , [10 , 10 , 1]);
    alpha = 0.999;
    G_Par = G_derivative / (1 - alpha*z^-1);
    %G_Par = G_derivative / (1 - z ^ -1);
end



%% Helper
function plotForReport(t, y, x_label, y_label, legends, varargin)
% plotForReport - Time series plotting for reports (supports multiple signals)
% legends must match number of signals

    % ---- Input checks ----
    if size(y,1) ~= length(t)
        error('Length of t must match number of rows in y');
    end

    nSignals = size(y,2);

    if nargin < 5 || isempty(legends)
        legends = strings(1,nSignals);
        for i = 1:nSignals
            legends(i) = "Signal " + i;
        end
    end

    if length(legends) ~= nSignals
        error('Number of legends must match number of signals in y');
    end

    % ---- Optional parameters ----
    p = inputParser;
    addParameter(p, 'LineWidth', 1.5);
    addParameter(p, 'Title', '');
    parse(p, varargin{:});

    lw = p.Results.LineWidth;
    title_text = p.Results.Title;
    

    % ---- Plot ----
    figure;
    hold on;
    grid on;

    for i = 1:nSignals
        plot(t, y(:,i), 'LineWidth', lw);
    end

    xlabel(x_label);
    ylabel(y_label);
    legend(legends, 'Location', 'best', 'FontSize', 14);
    title(title_text);
end

function bodeValidationPlotForReport(S_models, T_models, U_models, w, figureName, S_names, T_names, U_names)
% bodeValidationPlotForReport - Magnitude plots for S, T and U validation

    figure('Name', figureName);
    tiledlayout(3,1,'Padding','compact','TileSpacing','compact');

    % -----------------------------
    % Sensitivity function S
    % -----------------------------
    nexttile;
    hold on;
    grid on;
    set(gca, 'XScale', 'log');
    for i = 1:length(S_models)
        mag = squeeze(abs(freqresp(S_models{i}, w)));
        semilogx(w, 20*log10(mag), 'LineWidth', 1.4);
    end

    yline(0, '--', '0 dB');
    xlabel('Frequency [rad/s]');
    ylabel('Magnitude [dB]');
    title('Sensitivity function S');
    legend(S_names, 'Location', 'best', 'FontSize', 12);

    % -----------------------------
    % Complementary sensitivity T
    % -----------------------------
    nexttile;
    hold on;
    grid on;
    set(gca, 'XScale', 'log');
    for i = 1:length(T_models)
        mag = squeeze(abs(freqresp(T_models{i}, w)));
        semilogx(w, 20*log10(mag), 'LineWidth', 1.4);
    end

    yline(0, '--', '0 dB');
    xlabel('Frequency [rad/s]');
    ylabel('Magnitude [dB]');
    title('Complementary sensitivity function T');
    legend(T_names, 'Location', 'best', 'FontSize', 12);

    % -----------------------------
    % Input sensitivity U = KS
    % -----------------------------
    nexttile;
    hold on;
    grid on;
    
    set(gca, 'XScale', 'log');
    for i = 1:length(U_models)
        mag = squeeze(abs(freqresp(U_models{i}, w)));
        semilogx(w, 20*log10(mag), 'LineWidth', 1.4);
    end

    yline(0, '--', '0 dB');
    xlabel('Frequency [rad/s]');
    ylabel('Magnitude [dB]');
    title('Input sensitivity function U');
    legend(U_names, 'Location', 'best', 'FontSize', 12);
end

function [nA_p, nB_p, nP_min] = bezout_orders(A, B, Hr, Hs)
% bezout_orders - deg(A') and deg(P_min) for Bezout with fixed Hr, Hs

    nA_p = length(conv(A(:)', Hs)) - 1;
    nB_p = length(conv(B(:)', Hr)) - 1;
    nP_min = nA_p + nB_p - 1;
end

function P = pad_P_to_min_degree(P, A, B, Hr, Hs)
% pad_P_to_min_degree - add fast poles until deg(P) = deg(A')+deg(B')-1

    P = real(P(:)');
    [~, ~, nP_min] = bezout_orders(A, B, Hr, Hs);
    z_fast = 0.05;
    while length(P) - 1 < nP_min
        P = conv(P, [1, -1 / z_fast]);
    end
end

function z = poles_from_P(P)
% poles_from_P - closed-loop poles (forward z) from P(z^-1)

    z = roots(fliplr(real(P(:)')));
end

function sys = tf_zinv(num, den, Ts)
% tf_zinv - convert z^-1 polynomials to forward-z tf for simulation

    sys = tf(fliplr(num(:)'), fliplr(den(:)'), Ts);
end

function p = polyadd(p1, p2)
% polyadd - add polynomials in z^-1

    n = max(length(p1), length(p2));
    p1 = [p1(:)', zeros(1, n - length(p1))];
    p2 = [p2(:)', zeros(1, n - length(p2))];
    p = p1 + p2;
end

function [S_tf, U_tf] = rst_sens_tf(A, S, R, P, Ts)
% rst_sens_tf - chap3 slide 31: S = AS/P, U = AR/P

    S_tf = tf_zinv(conv(A, S), P, Ts);
    U_tf = tf_zinv(conv(A, R), P, Ts);
end

function mm = modulus_margin(S_tf)
% modulus_margin - chap3 slide 26: Mm = 1/||S||_inf

    ns = norm(S_tf, inf);
    if ns < 1e-12
        mm = inf;
    else
        mm = 1 / ns;
    end
end

function [R, S] = poleplace(B, A, Hr, Hs, P)
% poleplace - solve A*Hs*S' + B*Hr*R' = P (chap3 slide 16)

    B = B(:)'; A = A(:)'; P = P(:)';
    Aeq = conv(A, Hs);
    Beq = conv(B, Hr);
    na = length(Aeq) - 1;
    nb = length(Beq) - 1;
    np = length(P) - 1;

    r_order = np - nb;
    s_order = np - na;
    if r_order < 0 || s_order < 0
        error('poleplace: deg(P)=%d too small. Need deg(P)>=%d.', np, na + nb - 1);
    end

    B_mat = zeros(np + 1, r_order + 1);
    A_mat = zeros(np + 1, s_order + 1);
    for i = 1:r_order + 1
        B_mat(i:i + nb, i) = Beq';
    end
    for i = 1:s_order + 1
        A_mat(i:i + na, i) = Aeq';
    end

    theta = [B_mat, A_mat] \ P(:);
    R = real(conv(Hr, theta(1:r_order + 1)'));
    S = real(conv(Hs, theta(r_order + 2:end)'));
end

function P = poly_from_z_poles(zp)
% poly_from_z_poles - factor (1 - z^-1/zp) gives closed-loop pole at z = zp

    P = 1;
    for k = 1:length(zp)
        P = conv(P, [1, -1 / zp(k)]);
    end
end

function p = trim_poly(p, len)
% trim_poly - pad or truncate polynomial coefficient vector

    if length(p) < len
        p = [p, zeros(1, len - length(p))];
    else
        p = p(1:len);
    end
end

function [A, Bc, C, D] = tf2cc(num, den)
% tf2cc - controllable canonical form (z^-1 polynomials)

    den = den(:)'; num = num(:)';
    if abs(den(1)) > 1e-10
        num = num / den(1);
        den = den / den(1);
    end
    n = length(den) - 1;
    if length(num) < n + 1
        num = [num, zeros(1, n + 1 - length(num))];
    else
        num = num(1:n + 1);
    end

    b0 = num(1);
    A = [-den(2:end); eye(n - 1, n)];
    Bc = [1; zeros(n - 1, 1)];
    C = num(2:end) - b0 * den(2:end);
    D = b0;
end

function [R, S, gamma_opt] = rst_qoptimize_search(B, A, R0, S0, P, W1, nQ, Ts)
% rst_qoptimize_search - min ||U||_inf s.t. ||W1*S||_inf <= 1 (2-phase multistart)

    nq = nQ + 1;
    w = logspace(-1, log10(pi / Ts), 120);
    opts = optimset('Display', 'off', 'MaxIter', 350, 'MaxFunEvals', 2500);
    bestq = zeros(1, nq);
    bestW1 = w1_norm(bestq);
    for trial = 1:150
        q_try = (trial == 1) * zeros(1, nq) + (trial > 1) * (0.25 * randn(1, nq));
        w1v = w1_norm(q_try);
        if w1v < bestW1
            bestW1 = w1v;
            bestq = q_try;
        end
    end
    [bestq, ~] = fminsearch(@w1_only, bestq, opts);
    pen = 1e8;
    [bestq, ~] = fminsearch(@cost, bestq, opts);

    [R, S] = rs_from_q(bestq);
    gamma_opt = u_norm(bestq);

    function J = w1_only(q)
        J = (w1_norm(q) - 1)^2;
    end

    function J = cost(q)
        w1v = w1_norm(q);
        J = u_norm(q) + pen * max(0, w1v - 1)^2;
    end

    function g = u_norm(q)
        R = polyadd(R0, conv(A, q(:)'));
        g = fastHinf(tf_zinv(conv(A, R), P, Ts), w);
    end

    function g = w1_norm(q)
        S = polyadd(S0, -conv(B, q(:)'));
        g = fastHinf(W1 * tf_zinv(conv(A, S), P, Ts), w);
    end

    function [R, S] = rs_from_q(q)
        Q = q(:)';
        R = real(polyadd(R0, conv(A, Q)));
        S = real(polyadd(S0, -conv(B, Q)));
    end
end

function val = fastHinf(sys, w)
    fr = freqresp(minreal(sys), w);
    val = max(abs(fr(:)));
end

function [R, S, gamma_opt] = rst_qoptimize(B, A, R0, S0, P, W1, nQ, Ts)
% rst_qoptimize - min ||U||_inf s.t. ||W1*S||_inf <= 1 via SDP (bounded-real lemma)

    B = B(:)'; A = A(:)'; S0 = S0(:)'; R0 = R0(:)'; P = P(:)';
    [numW1, denW1] = tfdata(minreal(W1), 'v');
    denW1 = denW1(:)';
    nq = nQ + 1;
    den_u = P;
    den_wS = conv(denW1, P);

    Nu_cell = cell(nq, 1);
    for k = 1:nq
        ek = zeros(1, nq); ek(k) = 1;
        Nu_cell{k} = conv(A, conv(A, ek));
    end
    [A_u, B_u, C0u, D0u, Cu, Du] = q_cc_basis(conv(A, R0), Nu_cell, den_u);

    Nw_cell = cell(nq, 1);
    for k = 1:nq
        ek = zeros(1, nq); ek(k) = 1;
        Nw_cell{k} = -conv(numW1, conv(A, conv(B, ek)));
    end
    [A_w, B_w, C0w, D0w, Cw, Dw] = q_cc_basis(conv(numW1, conv(A, S0)), Nw_cell, den_wS);
    nu = size(A_u, 1);
    nw = size(A_w, 1);

    U0 = tf_zinv(conv(A, R0), P, Ts);
    gamma_low = 1e-4;
    gamma_high = max(100, 2 * norm(U0, inf));
    q_opt = zeros(1, nq);
    for iter = 1:30
        gamma_test = 0.5 * (gamma_low + gamma_high);
        [feas, q_val] = rst_q_feasible(A_u, B_u, C0u, D0u, Cu, Du, nu, ...
            A_w, B_w, C0w, D0w, Cw, Dw, nw, gamma_test, 1.0);
        if feas
            gamma_high = gamma_test;
            q_opt = q_val;
        else
            gamma_low = gamma_test;
        end
    end
    gamma_opt = gamma_high;
    Q = reshape(q_opt, 1, []);
    R = real(polyadd(R0, conv(A, Q)));
    S = real(polyadd(S0, -conv(B, Q)));
end

function [feas, q_val] = rst_q_feasible(Au, Bu, C0u, D0u, Cu, Du, nu, ...
    Aw, Bw, C0w, D0w, Cw, Dw, nw, gammaU, gammaS)
% rst_q_feasible - SDP feasibility via discrete bounded-real lemma

    nq = length(Cu);
    q = sdpvar(1, nq, 'full');
    Pu = sdpvar(nu, nu, 'symmetric');
    Pw = sdpvar(nw, nw, 'symmetric');

    C_u = C0u;
    D_u = D0u;
    C_w = C0w;
    D_w = D0w;
    for k = 1:nq
        C_u = C_u + q(k) * Cu{k};
        D_u = D_u + q(k) * Du{k};
        C_w = C_w + q(k) * Cw{k};
        D_w = D_w + q(k) * Dw{k};
    end

    lmi = [br_lemma(Au, Bu, C_u, D_u, Pu, gammaU), br_lemma(Aw, Bw, C_w, D_w, Pw, gammaS)];
    opts = sdpsettings('solver', 'mosek', 'verbose', 0, 'warning', 0);
    sol = optimize(lmi, [], opts);
    if sol.problem ~= 0
        opts.solver = 'sdpt3';
        opts.warning = 0;
        sol = optimize(lmi, [], opts);
    end
    feas = sol.problem == 0;
    q_val = value(q);
end

function [A, Bc, C0, D0, Ccell, Dcell] = q_cc_basis(num0, num_cell, den)
% q_cc_basis - CC form from chap3; same (A,B), affine (C,D) in Q

    den = den(:)' / den(1);
    n = length(den) - 1;
    A = [-den(2:end); eye(n - 1, n)];
    Bc = [1; zeros(n - 1, 1)];
    [C0, D0] = num_to_cc(num0, den, n);
    nq = length(num_cell);
    Ccell = cell(nq, 1);
    Dcell = cell(nq, 1);
    for k = 1:nq
        [Ck, Dk] = num_to_cc(num_cell{k}, den, n);
        Ccell{k} = Ck - C0;
        Dcell{k} = Dk - D0;
    end
end

function [C, D] = num_to_cc(num, den, n)
% num_to_cc - numerator coeffs to (C,D) for fixed CC (A,B) from den

    num = num(:)';
    den = den(:)' / den(1);
    if length(num) > n + 1
        [~, r] = deconv(fliplr(num), fliplr(den));
        num = fliplr(r);
    end
    num = [num, zeros(1, n + 1 - length(num))];
    num = num(1:n + 1);
    b0 = num(1);
    C = num(2:end) - b0 * den(2:end);
    D = b0;
end

function c = br_lemma(A, Bc, C, D, P, gamma)
% br_lemma - discrete bounded-real lemma (course form)

    c = [P >= 1e-8 * eye(size(A, 1)), [
        A' * P * A - P, A' * P * Bc, C';
        Bc' * P * A, Bc' * P * Bc - gamma, D';
        C, D, -gamma] <= 0];
end