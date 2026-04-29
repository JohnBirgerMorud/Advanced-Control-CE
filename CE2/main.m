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
Gf_2 = getNonParametricModel(y1,u1, Ts);
Gf_3 = getNonParametricModel(y1,u1, Ts);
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
G_c = d2c(ssest(Gf_3, 10, 'Ts',Ts));
[A,B,C,D] = ssdata (G_c);

K=1;
A_cl = A-B*K;
B_cl = B;
C_cl = C;
D_cl = D;


%%
n=size(A_cl, 1);
m = size(B,2);
gamma2=sdpvar(1,1);
P=sdpvar(n,n,'symmetric');
lmi=[A_cl*P + P*A_cl' + B*B', P*B;
    B'*P, -gamma2*eye(size(B,2))] <= 0;
lmi=[lmi, P>=0];
options=sdpsettings('solver','mosek');
optimize(lmi,gamma2,options);
gamma=sqrt(value(gamma2));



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