s = tf('s');

a=1; b=1;
G = (s^b - 1) / (s^2 + a*s + 10);
G_neg = ((-s)^b - 1)/(s^2 - a*s + 10);
[num, den] = tfdata(G*G_neg, 'v');


%% 1.1
[r,p,k] = residue(num,den);
% 1.1.1.1 Extract residues from poles in left half plane
norm1 = sqrt(real(sum(r(real(p) < 0)))); 

% 1.1.1.2 Frequence Response 
G_jw_norm = @(w) ((w.^2+1) ./ (w.^4-19*w.^2 + 100));
norm2 = sqrt(1/(2*pi) * integral(G_jw_norm, -inf, inf));

% 1.1.1.3 With impulse response
t = linspace(0, 10^2, 10^8);   % choose large Tfinal
[g, t] = impulse(G, t);
dt = t(2)-t(1);
norm3 = sqrt(transpose(g)*g *dt);

%1.1.1.4
[A,B,C,D] = ssdata(G);
syms l1 l2 l3 l4
L = [l1, l2; l3, l4];
eq = A*L + L*transpose(A) + B*transpose(B) == 0;
sol = solve(eq, [l1, l2, l3, l4]);
L = double([sol.l1, sol.l2; sol.l3, sol.l4]);
norm4 = sqrt(trace(C*L*transpose(C)));

%1.1.1.5 Validate with norm
error1 = abs(norm(G, 2) - norm1);
error2 = abs(norm(G, 2) - norm2);
error3 = abs(norm(G, 2) - norm3);
error4 = abs(norm(G, 2) - norm4);

%% 1.3 Uncertainty modelling
a = ureal('a', 3, 'PlusMinus', 1);
b = ureal('b', 4, 'PlusMinus', 1);
c = ureal('c', 12, 'PlusMinus', 2);

G_nom = 3/(s^2 + 4*s + 12);
G_uncertain = a/(s^2 + b*s + c);

uset_20 = usample(G_uncertain, 20);
uset_200 = usample(G_uncertain, 200);

[P1_order1, info_mul_20_order1] = ucover(uset_20, G_nom, 1,  'InputMult');
[P2_order1, info_mul_200_order1] = ucover(uset_200, G_nom, 1,  'InputMult');
[P1_order2, info_mul_20_order2] = ucover(uset_20, G_nom, 2,  'InputMult');
[P2_order2, info_mul_200_order2] = ucover(uset_200, G_nom, 2,  'InputMult');

W_mult_20_order1 = info_mul_20_order1.W1;
W_mult_200_order1 = info_mul_200_order1.W1;
W_mult_20_order2 = info_mul_20_order2.W1;
W_mult_200_order2 = info_mul_200_order2.W1;
Error_mul_20 = (uset_20 - G_nom)/G_nom;
Error_mul_200 = (uset_200 - G_nom)/G_nom;


%% Plot
figure('Name', 'Figure 0');
bodemag(W_mult_20_order1,'b', W_mult_200_order1,'g');
grid on
ylabel('Magnitude')
title('Comparison of Multiplicative Uncertainty Filters')
legend('W_{mult}, 20 samples','W_{mult}, 200 samples','Location','best')

% Plot 20-sample set
figure('Name', 'Figure 1');
bodemag(Error_mul_20, 'b--', W_mult_20_order1, 'r', W_mult_200_order1, 'g')
grid on
title('Multiplicative Uncertainty: 20 Samples')
ylabel('Magnitude')
legend('Multiplicative Error','W_{mult_order1}','W_{mult_order2}', 'Location','best')

figure('Name', 'Figure 2');
bodemag(Error_mul_200, 'b--', W_mult_20_order1, 'r')
grid on
title('Comparison of 20-sample Weight vs 200-sample Errors')
ylabel('Magnitude')
xlabel('Frequency (rad/s)')
legend('200-Sample Multiplicative Error','20-Sample W_{mult, order2}','Location','best')
%% 1.3.2 Additive uncertainty
[P_add, info_add] = ucover(uset_200, G_nom, 1 , 'Additive');
E_add = uset_200 - G_nom;

close all;
figure
hold on; grid on;
bodemag(E_add, 'b', info_add.W1, 'r--')
figure
bodemag(G_nom * W_mult_200_order1, 'b', info_add.W1, 'r')

