clc, clear, close all

N = 64^2;
dt = 2.3e-3;
num_mults = 0;
num_solves = 1;

timesteps = 2*pi/dt;
cholesky = N^1.5;
cost_mult = 5*N;
cost_solve = N*log10(N);

cost = cholesky + timesteps*(num_mults*cost_mult+num_solves*cost_solve)