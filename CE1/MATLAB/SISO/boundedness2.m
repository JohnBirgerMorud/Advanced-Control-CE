s = tf('s');
b = 1;

% Sweep a values and compute ||G||_inf
a_values = linspace(0.001, 2, 100);   % only stable region a > 0
norm_inf_vals = zeros(size(a_values));
for i = 1:length(a_values)
    G = (s^b - 1) / (s^2 + a_values(i)*s + 10);
    norm_inf_vals(i) = norm(G, Inf);
end

figure;
plot(a_values, norm_inf_vals, 'b', 'LineWidth', 1.5);
xlabel('a');
ylabel('||G||_\infty');
title('||G||_\infty vs a for b=1');
grid on;