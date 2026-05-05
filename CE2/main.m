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


%% Compute weighting filter
Gmm = stack(1, Gf_1, Gf_2, Gf_3, parametric_1, parametric_2, parametric_3); 
G_nom = (Gf_1 + Gf_2 + Gf_3) / 3;
N = 2;
[Gu ,info] = ucover(Gmm, G_nom, N);
W2 = info.W1opt;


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
% Create transfer function object
plotForReport()

%% Functions
function G = getNonParametricModel(y, u, Ts)
    Z = detrend ( iddata (y , u , Ts , 'Period', 8191) ) ;
    freqs = ( pi /4096: pi /4096: pi ) / Ts;
    G = spa (Z , 8191 , freqs );
end

function [G_Par, G_derivative] = getParametricModel(y,u, Ts)
    y_derivative = lsim (1 - tf ('z', Ts ) ^ -1 , y ) ;
    Z = detrend ( iddata ( y_derivative , u , Ts , 'Period', 8191) ) ;
    z = tf ('z', Ts ) ;
    G_derivative = oe (Z , [10 , 10 , 1]);
    G_Par = G_derivative / (1 - z ^ -1);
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