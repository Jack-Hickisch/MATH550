clc, clear, close all

[xdomain,ydomain] = deal([0,2*pi]);
tdomain = [0,2*pi];
N =  [64,128];                                                    % grid sizes
FE.Nt = 2000:4000:14000;                                             % number of time steps
h =  (xdomain(2)-xdomain(1))./(N -1);                             % step sizes (same for x and y in this case)
FE.dts = (tdomain(2)-tdomain(1))./(FE.Nt-1);                        % time step sizes

[x,y,X,Y] = deal(cell(length(N),1));                              % setup stuff for each N
[FE.t] = deal(cell(length(FE.dts),1));

for n = 1:length(N)
    x{n} = linspace(xdomain(1),xdomain(2),N(n));
    y{n} = linspace(ydomain(1),ydomain(2),N(n));
    [X{n},Y{n}] = meshgrid(x{n},y{n});
end

for dt_i = 1:length(FE.Nt)
   FE.t{dt_i} = tdomain(1):FE.dts(dt_i):tdomain(2);
end

[AN_solFE,FE_sol] = deal(cell(length(FE.Nt),length(FE.t{length(FE.Nt)}),length(N)));


for n = 1:length(N)
    for dt_i = 1:length(FE.Nt)
       [AN_solFE{dt_i,1,n},FE_sol{dt_i,1,n}] = deal(cos(10*FE.t{dt_i}(1))*sin(X{n}).*sin(Y{n})); %first time step known so set it
       for t_i = 2:length(FE.t{dt_i})
           AN_solFE{dt_i,t_i,n} = cos(10*FE.t{dt_i}(t_i))*sin(X{n}).*sin(Y{n});

           FE_t = AN_solFE{dt_i,t_i,n}; %initializing entire FE array at this time set to analytic solution to get boundary values and then we will edit interior
           FE_tminus1 = FE_sol{dt_i,t_i-1,n}; %values at last time step

           fxyttemp = (2*cos(10*FE.t{dt_i}(t_i-1)) - 10*sin(10*FE.t{dt_i}(t_i-1))) ...
                      .* sin(X{n}(2:end-1, 2:end-1)) .* sin(Y{n}(2:end-1, 2:end-1)); %forcing function

           % clever way to compute vectorized laplacian numerator
           numeratortemp = -4 * FE_tminus1(2:end-1, 2:end-1) ...
                              + FE_tminus1(3:end, 2:end-1) ...    % j+1, i
                              + FE_tminus1(1:end-2, 2:end-1) ...  % j-1, i
                              + FE_tminus1(2:end-1, 3:end) ...    % j, i+1
                              + FE_tminus1(2:end-1, 1:end-2);     % j, i-1

           FE_t(2:end-1, 2:end-1) = (numeratortemp/h(n)^2 + fxyttemp)*FE.dts(dt_i) + FE_tminus1(2:end-1, 2:end-1);

           FE_sol{dt_i,t_i,n} = FE_t;
       end
    end
end


BE.Nt = 2:1:10;                                             % number of time steps
BE.dts = (tdomain(2)-tdomain(1))./(BE.Nt-1);                         % time step sizes
[BE.t] = deal(cell(length(BE.dts),1));
for dt_i = 1:length(BE.Nt)
   BE.t{dt_i} = tdomain(1):BE.dts(dt_i):tdomain(2);
end

[AN_solBE,BE_sol] = deal(cell(length(FE.Nt),length(FE.t{length(FE.Nt)}),length(N)));

for n = 1:length(N)
    for dt_i = 1:length(FE.Nt)
       [AN_solBE{dt_i,1,n},BE_sol{dt_i,1,n}] = deal(cos(10*FE.t{dt_i}(1))*sin(X{n}).*sin(Y{n})); %first time step known so set it
       for t_i = 2:length(FE.t{dt_i})
           AN_solBE{dt_i,t_i,n} = cos(10*FE.t{dt_i}(t_i))*sin(X{n}).*sin(Y{n});

           BE_t = AN_solBE{dt_i,t_i,n}; %initializing entire BE array at this time set to analytic solution to get boundary values and then we will edit interior
           
           FE_tminus1 = FE_sol{dt_i,t_i-1,n}; %values at last time step

           fxyttemp = (2*cos(10*FE.t{dt_i}(t_i-1)) - 10*sin(10*FE.t{dt_i}(t_i-1))) ...
                      .* sin(X{n}(2:end-1, 2:end-1)) .* sin(Y{n}(2:end-1, 2:end-1)); %forcing function

           % clever way to compute vectorized laplacian numerator
           numeratortemp = -4 * FE_tminus1(2:end-1, 2:end-1) ...
                              + FE_tminus1(3:end, 2:end-1) ...    % j+1, i
                              + FE_tminus1(1:end-2, 2:end-1) ...  % j-1, i
                              + FE_tminus1(2:end-1, 3:end) ...    % j, i+1
                              + FE_tminus1(2:end-1, 1:end-2);     % j, i-1

           FE_t(2:end-1, 2:end-1) = (numeratortemp/h(n)^2 + fxyttemp)*FE.dts(dt_i) + FE_tminus1(2:end-1, 2:end-1);

           FE_sol{dt_i,t_i,n} = FE_t;
       end
    end
end

% FE_sol_checker = FE_sol(:,:,1);
% AN_sol_checker = AN_solFE(:,:,1);
% % 
% % FE_sol_checker{1,5} - AN_sol_checker{1,5}*2
% 
% surf(X{1},Y{1},AN_solFE{1,5,1})
% figure(2)
% surf(X{1},Y{1},FE_sol{1,5,1})