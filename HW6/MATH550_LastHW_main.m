clc, clear, close all

font = 24;

f = @(th,ph) -2*cos(th);
u_ex = @(th,ph) cos(th);
epsilon = 1e-8;

% N defines the level of refinement for the sphere.
% Increasing N by 1 roughly halves the average edge length
N = 1:1:4;

[V,T,phi,theta,u_FEM,f_i,u_ex_i,S,M] = deal(cell(length(N),3));
[h_mesh,L2_error] = deal(zeros(length(N),3));

model = femodel(Geometry=multisphere(1));

for n = 1:length(N) 
    [V{n,1},T{n,1}] = icosphere(N(n));
    [V{n,2},T{n,2}] = spheretri(N(n)*500);

    %%%%%%% AI section %%%%%%%%%
    h_target = 0.5^(N(n));
    model = generateMesh(model, ...
    Hmax = h_target, ...
    Hmin = 0.7 * h_target, ...
    Hgrad = 1.1, ...
    GeometricOrder = "linear");
    mesh = model.Geometry.Mesh;
    
    nodes = mesh.Nodes';
    tets = mesh.Elements';
    
    % 1. Extract all 4 faces of every tetrahedron (orientation-independent)
    all_faces = [tets(:, [1 2 3]);
                 tets(:, [1 2 4]);
                 tets(:, [1 3 4]);
                 tets(:, [2 3 4])];
    
    % 2. Boundary faces appear ONCE; interior shared faces appear TWICE
    sorted_faces = sort(all_faces, 2);
    [~, ia, ic] = unique(sorted_faces, 'rows');
    counts = accumarray(ic, 1);
    T_raw = all_faces(ia(counts == 1), :);
    
    % 3. Keep only boundary vertices and remap indices to 1..N_surf
    [used_nodes, ~, remap] = unique(T_raw(:));
    V_raw = nodes(used_nodes, :);
    T_raw = reshape(remap, size(T_raw));
    
    % 4. Weld any duplicate vertices within tolerance
    [V{n,3}, ~, ic_weld] = uniquetol(V_raw, 1e-10, 'ByRows', true);
    T{n,3} = reshape(ic_weld(T_raw), size(T_raw));
    
    % 5. Remove any degenerate triangles & snap onto unit sphere
    valid = (T{n,3}(:,1) ~= T{n,3}(:,2)) & ...
            (T{n,3}(:,2) ~= T{n,3}(:,3)) & ...
            (T{n,3}(:,3) ~= T{n,3}(:,1));
    T{n,3} = T{n,3}(valid, :);
    V{n,3} = V{n,3} ./ vecnorm(V{n,3}, 2, 2);
    
    % Enforce consistent outward-pointing orientation on all triangles
    v1 = V{n,3}(T{n,3}(:,1), :);
    v2 = V{n,3}(T{n,3}(:,2), :);
    v3 = V{n,3}(T{n,3}(:,3), :);
    normals = cross(v2 - v1, v3 - v1, 2);
    centroids = (v1 + v2 + v3) / 3;
    
    % Flip vertex order (swap col 2 and 3) wherever normal points inward
    inward = dot(normals, centroids, 2) < 0;
    T{n,3}(inward, [2 3]) = T{n,3}(inward, [3 2]);
    %%%%%%%%%%%%%%%%% end AI section %%%%%%%%%%%%%%%%%%

    for s = 1:3
        h_mesh(n,s) = min(pdist(V{n,s}));
        
        [S{n,s},M{n,s}] = get_FEM_Mats(V{n,s},T{n,s});
        
        % V is an N_v X 3 array of vertices
        [phi{n,s}, theta{n,s}, ~] = cart2sph(V{n,s}(:, 1), V{n,s}(:, 2), V{n,s}(:, 3));
        theta{n,s} = -theta{n,s} + pi/2; % fixed from assignment description
        f_i{n,s} = f(theta{n,s},phi{n,s});

        if s == 3
            %% also AI way to do this
            w = M{n,s} * ones(size(S{n,s}, 1), 1);  % discrete area weights (M * 1)
            A = [S{n,s}, w; w', 0];
            rhs = [M{n,s} * f_i{n,s}; 0];
            sol = A \ rhs;
            u_FEM{n,s} = sol(1:end-1);
        else
            u_FEM{n,s} = (S{n,s}+epsilon*eye(length(S{n,s})))\(M{n,s}*f_i{n,s});
        end
        
        u_ex_i{n,s} = u_ex(theta{n,s},phi{n,s});
        
        L2_error(n,s) = sqrt((u_ex_i{n,s}-u_FEM{n,s})'*M{n,s}*(u_ex_i{n,s}-u_FEM{n,s}));
    end
end



subplot(1,2,1)
loglog(h_mesh(:,1),L2_error(:,1),LineWidth=4,LineStyle=":")
hold on
loglog(h_mesh(:,2),L2_error(:,2),LineWidth=4,LineStyle="--")
hold on
loglog(h_mesh(:,3),L2_error(:,3),LineWidth=4)
set(gca, 'TickLabelInterpreter', 'latex')
box on
grid on
ax = gca;
ax.LineWidth = 2;
xlabel("Minimum Edge Length (h)",Interpreter="latex")
ylabel("$\Vert u^{\mathrm{exact}} - u^{\mathrm{FEM}} \Vert_{L^2}^2$",Interpreter="latex")
title("Error Convergence Plot",Interpreter="latex")
fontsize(font,"points")
legend("isoshpere","spheretri","PDE Toolbox ",Location='southoutside',Interpreter="latex", NumColumns=3)


subplot(1,2,2)
patch('Vertices', V{end,1}, 'Faces', T{end,1}, 'FaceVertexCData', u_FEM{end,1}, 'FaceColor', 'flat', 'FaceAlpha', 0.6)
view(3) %3D instead of top down
axis equal
cb = colorbar;
cb.TickLabelInterpreter = 'latex';
cb.Label.String = '$u(\theta)$';
cb.Label.Interpreter = 'latex';
cb.Label.FontSize = font;            
box on
grid on
ax = gca;
ax.LineWidth = 2;
fontsize(font,"points")
title("Poisson Equation on Sphere",Interpreter="latex")
set(gca, 'TickLabelInterpreter', 'latex')


window_size_for_export = [0, 50, 1920, 975];
set(gcf, 'Units', 'pixels', 'Position', window_size_for_export);
exportgraphics(gcf, sprintf('Fig_%d.pdf', 1), 'ContentType', 'vector');




function [S,M] = get_FEM_Mats(V,T)
    [S_lcl,M_lcl,S_gbl,M_gbl] = deal(cell(length(T),1));
    [S,M]                     = deal(sparse(max(T(:)),max(T(:))));
    for k = 1:length(T)
        % get vertex indices of k^th triangle as 1x3 vector of integers
        tri = T(k,:);
        % parse each index from 'tri'
        k_1 = tri(1);
        k_2 = tri(2);
        k_3 = tri(3);
        % get the 3D positions of the vertices
        r_1 = V(k_1,:);
        r_2 = V(k_2,:);
        r_3 = V(k_3,:);

        E1 = r_3 - r_2;
        E2 = r_1 - r_3;
        E3 = r_2 - r_1;

        A = 0.5 * norm(cross(E1,E2));
        S_lcl{k} = 1/(4*A)*[E1*E1',E1*E2',E1*E3';
                            E2*E1',E2*E2',E2*E3';
                            E3*E1',E3*E2',E3*E3'];

        M_lcl{k} = A/12*(ones(3)+eye(3));

        %%% global calculation %%%

        [S_gbl{k},M_gbl{k}] = deal(sparse(max(T(:)),max(T(:)))); 
        % Assemble local matrices into global sparse matrices
        S_gbl{k}(tri,tri) = S_lcl{k};
        M_gbl{k}(tri,tri) = M_lcl{k};

        % overall global
        S = S - S_gbl{k}; %make stiffness matrix negative like discussed in class (-= not +=) mistake in assignment description
        M = M + M_gbl{k};
    end
end