s = tf('s');

a=1; b=1;
G = (s^b - 1) / (s^2 + a*s + 10);
G_neg = ((-s)^b - 1)/(s^2 - a*s + 10);

[num, den] = tfdata(G*G_neg, 'v');


[r,p,k] = residue(num,den);
% Extract residues from poles in left half plane
G_2norm = sqrt(real(sum(r(real(p) < 0)))); 




% 
% num = [1 -1];
% den = [1 1 10];
% 
% num_neg = [-1 -1];
% den_neg = [1 -1 10];