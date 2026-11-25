clc, clear, close all

[xdomain,ydomain] = deal([0,1]);
tdomain = [0,800];
Ns = 128;   % Grid spacing in space
Nt = 2000; % Grid spacing in time

h = (xdomain(2)-xdomain(1))/(Ns-1); % step sizes (same for x and y in this case)
dt = (tdomain(2)-tdomain(1))/(Nt-1); 
ts = tdomain(1):dt:tdomain(2);
epsilon = h;

x = linspace(xdomain(1),xdomain(2),Ns);
y = linspace(ydomain(1),ydomain(2),Ns);
[X,Y] = meshgrid(x,y);

phi_0 = -1*ones(Ns);
rng(40); %seed random number generator to produce repeatable results
half_filled = 0;

while ~half_filled
    randx = rand;
    randy = rand;
    randd = .25*rand+.05;

    ilist = [];
    jlist = [];
    already_used = 0;
    if sum(phi_0, "all") < 0
        for i = 1:Ns
            for j = 1:Ns
                if (x(i)-randx)^2 + (y(j)-randy)^2 <= (0.5*randd)^2
                    if phi_0(j,i) == 1
                        already_used = 1;
                    end
                    ilist = [ilist, i];
                    jlist = [jlist, j];
                end
            end
        end

        if ~already_used
            for i = 1:length(ilist)
               phi_0(jlist(i),ilist(i)) = 1;
            end
        else
            already_used = 0;
        end
    else
        half_filled = 1;
    end
end


%%%%%%%%%%%%%%%%%%%% make A %%%%%%%%%%%%%%%%%%%%%%%%%%
% Get grid dimensions
[Ny, Nx] = size(phi_0);

% -------------------------------------------------------------
% Construct the 1D Laplacian matrix for the X-direction
% -------------------------------------------------------------
ex = ones(Nx, 1);
Lx = spdiags([ex -2*ex ex], [-1 0 1], Nx, Nx);

% Apply Zero Neumann BCs using ghost nodes (phi_{-1} = phi_{1})
% This makes the boundary derivative evaluate to zero.
Lx(1, 2) = 2;         
Lx(Nx, Nx-1) = 2;     
Lx = Lx / h^2;

% -------------------------------------------------------------
% Construct the 1D Laplacian matrix for the Y-direction
% -------------------------------------------------------------
ey = ones(Ny, 1);
Ly = spdiags([ey -2*ey ey], [-1 0 1], Ny, Ny);

% Apply Zero Neumann BCs 
Ly(1, 2) = 2;         
Ly(Ny, Ny-1) = 2;     
Ly = Ly / h^2;

% -------------------------------------------------------------
% Construct the full 2D Laplacian using Kronecker products
% -------------------------------------------------------------
% Since MATLAB vectorizes 2D arrays column-by-column (y-coord varies first), 
% L = (I_x kron L_y) + (L_x kron I_y)
Ix = speye(Nx);
Iy = speye(Ny);
L = kron(Ix, Ly) + kron(Lx, Iy);

% -------------------------------------------------------------
% Backward Euler Step Setup & Solve
% -------------------------------------------------------------
% Form the system: A * phi_star = phi_n
% A = (I - dt * epsilon^2 * L)
I2D = speye(Nx * Ny);
A = I2D - dt * epsilon^2 * L;
dA = decomposition(A);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% Implmenting Flippy Splitting

phi = cell(Nt,1);

phi_prev = phi_0;
phi{1} = phi_0;
mass = zeros(Nt,1);
mass(1) = 0; % we already set this up since the mean = 0

flip = 'AB';

F = @(phi) 0.25*(phi.^2-1).^2;

Beta_n_plus1 = @(h, phi_0, phi_2star) 1/h * sum(phi_0-phi_2star,'all')/sum(sqrt(F(phi_2star)),'all');

for n = 2:Nt
    switch flip
        case 'AB'
            phi_star = Backward_Euler_1_step(phi_prev, dA);
            phi_2star = ODE_sol(phi_star, dt);
            phi_next = Beta_n_plus1(h, phi_0, phi_2star)*sqrt(F(phi_2star))*h+phi_2star;
            flip = 'BA';
        case 'BA'
            phi_star = Beta_n_plus1(h, phi_0, phi_prev)*sqrt(F(phi_prev))*h+phi_prev;
            phi_2star = ODE_sol(phi_star, dt);
            phi_next = Backward_Euler_1_step(phi_2star, dA);
            flip = 'AB';
    end
    phi{n} = phi_next;
    mass(n) = h^2*sum(phi{n},'all');
    phi_prev = phi_next;
end

function phi_starB = ODE_sol(phi_n, t)
    phi_starB = phi_n*exp(t)./sqrt(1+phi_n.^2*(exp(2*t)-1));
end

TPLOTS = [0,2,5,10,15,20,40,100,150,200,300,800];
for i = 1:length(TPLOTS)
    [~, idx] = min(abs(ts - TPLOTS(i)));
    t_plot_i(i) = idx;
end

for i = 1:length(TPLOTS)
    subplot(3,4,i)
    pcolor(X,Y,phi{t_plot_i(i)})
    shading interp;
    colormap(slanCM('haline'));
    colorbar
    axis square
    drawnow

    xlabel('$x$', 'Interpreter', 'latex');
    ylabel('$y$', 'Interpreter', 'latex');
    title(strcat('$t=', num2str(TPLOTS(i)),'\ \mathrm{[s]}$'),Interpreter='latex')
    c = colorbar;
    set(c, 'TickLabelInterpreter', 'latex');
    clim([-1 1])
    fontsize(14,"points")
    set(gca, 'TickLabelInterpreter', 'latex')
    box on
    grid on
    xticks(0:.2:1)
    yticks(0:.2:1)
    ax1 = gca;
    ax1.LineWidth = 2;
end

window_size_for_export = [0, 50, 1920, 975];
set(gcf, 'Position', window_size_for_export);
exportgraphics(gcf,"3a.jpg")


% subplot(1,2,1)
% pcolor(X,Y,phi{Nt})
% shading interp;
% colormap(slanCM('haline'));
% axis square
% xlabel('$x$', 'Interpreter', 'latex');
% ylabel('$y$', 'Interpreter', 'latex');
% title('Solution at $t=50 \ \mathrm{[s]}$',Interpreter='latex')
% c = colorbar;
% set(c, 'TickLabelInterpreter', 'latex');
% clim([-1 1])
% fontsize(24,"points")
% set(gca, 'TickLabelInterpreter', 'latex')
% box on
% grid on
% xticks(0:.2:1)
% yticks(0:.2:1)
% ax1 = gca;
% ax1.LineWidth = 2;
% 
% subplot(1,2,2)
% plot(ts,mass,LineWidth=4,Color='#7E2F8E')
% box on
% grid on
% fontsize(24,"points")
% set(gca, 'TickLabelInterpreter', 'latex')
% xlabel('$t \ \mathrm{[s]}$', 'Interpreter', 'latex');
% ylabel('$\int \phi (x, y, t) d x d y$', 'Interpreter', 'latex');
% title('Total Mass of System vs Time',Interpreter='latex')
% ax1 = gca;
% ax1.LineWidth = 2;


function phi_starA = Backward_Euler_1_step(phi_n, dA)
    % BACKWARD_EULER_1_STEP Takes a single implicit time step for the 2D diffusion PDE
    % 
    % PDE: d(phi)/dt = epsilon^2 * Laplacian(phi)
    % BCs: Zero Neumann (zero gradient perpendicular to boundaries)
    
    % Get grid dimensions
    [Ny, Nx] = size(phi_n);

    
    % Flatten phi_n to a column vector, solve, and reshape back to 2D
    phi_star_vec = dA \ phi_n(:);
    phi_starA = reshape(phi_star_vec, Ny, Nx);
    
end