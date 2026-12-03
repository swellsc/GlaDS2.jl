function box50by15 = make_50by15_meshes()
% box50by15 = make_50by15_meshes()
%
% Makes the box meshes of different density.
%
% Dirichlet on front, no flux the rest.

% the path of this mfile (used for paths below)
mfiledir = [fileparts(mfilename('fullpath')), '/'];

% make the box and write it to a file which the meshing library (Triangle) knows
% 47668 is where H=0
boundary_xy = [0, 0;
               47668, 0;
               47668, 15e3;
               0, 15e3];
lake = [1e4, 7.5e3]; % coords of lake

% boundary marks>0 on edge:
bmark = [2;1;1;2];         % just a mark which is given to the nodes on the boundary
bmark_edge = [2;1;2;4];  % just a mark which is given to the edges on the boundary

maxareas = 250000000*[0.1, 0.01, 5e-3, 2.5e-3, 1e-3, 0.79e-3, 0.5e-3]; %, 0.2e-3, 1e-4]; % area of triangle , 1e-4

% cell array holding all the meshes
box50by15 = {};
for ii=1:length(maxareas)
    box50by15{ii} = make_mesh(boundary_xy, bmark, bmark_edge, maxareas(ii),[],[],[],[],[],[],lake);
end

save([mfiledir, '/box50by15.mat'], 'box50by15');
