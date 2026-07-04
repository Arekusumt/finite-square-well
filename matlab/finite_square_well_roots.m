% finite_square_well_roots.m
% ---------------------------------------------------------------
% Numerical roots of the finite square well (from the report appendix).
% Solves the two transcendental equations for rho0 = 5, i.e. the exercise
% units L = m = hbar = 1 and V0 = 50. Runs in MATLAB or free GNU Octave.
% ---------------------------------------------------------------

clc; clear; close all;

rho0 = 5;

f_sym  = @(s)  s.*tan(s) - sqrt(rho0^2 - s.^2);
f_anti = @(s) -s.*cot(s) - sqrt(rho0^2 - s.^2);

% One root is searched in each interval where the equation is valid.
s1 = fzero(f_sym , 1.3);
a1 = fzero(f_anti, 2.6);
s2 = fzero(f_sym , 3.8);
a2 = fzero(f_anti, 4.9);

sigma = [s1 a1 s2 a2];
E = 2*sigma.^2;

disp('sigma values:')
disp(sigma)
disp('energies:')
disp(E)
