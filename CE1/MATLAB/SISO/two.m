s = tf('s');

a=1; b=1;
G = (s^b - 1) / (s^2 + a*s + 10);
G_neg = ((-s)^b - 1)/(s^2 - a*s + 10);
[num, den] = tfdata(G*G_neg, 'v');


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