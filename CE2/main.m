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

Gf_1 = getParametricModel(y1,u1, Ts);
Gf_2 = getParametricModel(y1,u1, Ts);
Gf_3 = getParametricModel(y1,u1, Ts);
[non_parametric_1, G_der1] = getNonParametricModel(y1,u1, Ts);
[non_parametric_2, G_der2] = getNonParametricModel(y2,u2, Ts);
[non_parametric_3, G_der3] = getNonParametricModel(y3,u3, Ts);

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
Gmm = stack(1, Gf_1, Gf_2, Gf_3, non_parametric_1, non_parametric_2, non_parametric_3); 
G_nom = (Gf_1 + Gf_2 + Gf_3 ) / 3;
[Gu ,info] = ucover(Gmm, G_nom, N);
W2 = info.W1opt;



%% Functions
function G = getParametricModel(y, u, Ts)
    Z = detrend ( iddata (y , u , Ts , 'Period', 8191) ) ;
    freqs = ( pi /4096: pi /4096: pi ) / Ts;
    G = spa (Z , 8191 , freqs );
end

function [G_nonPar, G_derivative] = getNonParametricModel(y,u, Ts)
    y_derivative = lsim (1 - tf ('z', Ts ) ^ -1 , y ) ;
    Z = detrend ( iddata ( y_derivative , u , Ts , 'Period', 8191) ) ;
    z = tf ('z', Ts ) ;
    G_derivative = oe (Z , [10 , 10 , 1]);
    G_nonPar = G_derivative / (1 - z ^ -1);
end