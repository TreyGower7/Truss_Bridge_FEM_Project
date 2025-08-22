%-------------------------PROGRAM DESCRIPTION------------------------------
%This program is developed for the analysis of 2D truss structures 
%COE 321K Spring 2024
%**************************************************************************
clc;  clear all; hold off;
%**************************************************************************
%Read data from input file

finput = fopen('/Users/treygower/Library/CloudStorage/OneDrive-TheUniversityofTexasatAustin/STRUCT_A/input_sample.txt');

nnode = fscanf(finput, ['nodes: %d\n %*s %*s\n']);        % # of nodes
size_nc = [2, nnode];
node_coor = fscanf(finput,'%f',size_nc);          % coordinates of each node
node_coor = transpose(node_coor);

nelem = fscanf(finput, ['\n elements: %d\n %*s %*s %*s %*s\n']);% # of elements
size_ne = [4, nelem];
elemdata = fscanf(finput,'%f',size_ne); % node1, node2, Area, Young's Modulus
elemdata = transpose(elemdata);

nforce = fscanf(finput, ['\n force_BCs: %d\n %*s %*s %*s\n']);% # of force BCs
size_nf = [3, nforce];
forcedata = fscanf(finput,'%f',size_nf);    % node, degree of freeedom, value
forcedata = transpose(forcedata);

ndisp = fscanf(finput, ['\n displacement_BCs: %d\n %*s %*s %*s\n']);% number of displacement BCs
size_nf = [3, ndisp];
dispdata = fscanf(finput,'%f',size_nf); % node, degree of freedom, value
dispdata = transpose(dispdata);

fclose(finput);                                      % close the input file

%**************************************************************************
%************   Create global stiffness matrix K and force vector P
[K,P] = build_KP(nnode,node_coor,nelem,elemdata,nforce,forcedata);

%**************************************************************************
%************   Modify K and P to account for boundary conditions

M = 100000000*elemdata(1,4);               % set number of penalty method
[K,P] = bound_cond(K,P,ndisp,dispdata,M);

%**************************************************************************
%************     Solve for displacements   

U=K\P;

%**************************************************************************
%************     Solve for reactions Ps and internal forces F
[Ps,F,Sigma] = forces(nnode,node_coor,nelem,elemdata,ndisp,dispdata,U,M);

%**************************************************************************
%************     Give output 
disp('     DISPLACEMENT RESULTS (inches)       ')
disp('     Node        x-dir(u)        y-dir(v)')
disp('                                         ')
Up=zeros(nnode,3);
for i=1:nnode
   Up(i,1)=i;
   Up(i,2)=U(2*i-1);
   Up(i,3)=U(2*i);
end
fprintf('     %i %18.3E %15.3E\n',transpose(Up))
%***********************
disp('                                         ')
disp('                                         ')
disp('     REACTION RESULTS (lbs)              ')
disp('     Node        x-dir(u)        y-dir(v)')
disp('                                         ')
Pp=zeros(nnode,3);
for i=1:nnode
   Pp(i,1)=i;
   Pp(i,2)=Ps(i,1);
   Pp(i,3)=Ps(i,2);
end
fprintf('     %i %18.3f %15.3f\n',transpose(Pp))
%***********************
disp('                                         ')
disp('                                         ')
disp('     MEMBER FORCES AND STRESSES          ')
disp('     Elem.       Force(lbs)   Stress(psi)')
disp('                                         ')
Fp=zeros(nelem,3);
for i=1:nelem
   Fp(i,1)=i;
   Fp(i,2)=F(i);
   Fp(i,3)=Sigma(i);
end
fprintf('     %i %18.3f %15.3f\n',transpose(Fp))
disp('                                         ')
disp('                                         ')
%*************************************************************************
%********   Show deformed structure (magnified k times)
k = 1000;
limits=[min(node_coor(:,1))-1, max(node_coor(:,1))+1, min(node_coor(:,2))-1, max(node_coor(:,2))+1];
Coord1 = zeros(length(elemdata),4);
for i=1:length(elemdata)
   Coord1(i,1:2) = node_coor(elemdata(i,1),1:2);
   Coord1(i,3:4) = node_coor(elemdata(i,2),1:2);
end
X1 = [Coord1(:,1) Coord1(:,3)];
Y1 = [Coord1(:,2) Coord1(:,4)];

node_coor = node_coor+k*Up(:,2:3)/12;
for i=1:length(elemdata)
   Coord2(i,1:2) = node_coor(elemdata(i,1),1:2);
   Coord2(i,3:4) = node_coor(elemdata(i,2),1:2);
end
X2 = [Coord2(:,1) Coord2(:,3)];
Y2 = [Coord2(:,2) Coord2(:,4)];

plot(X1(1,:),Y1(1,:),'b','LineWidth',5),hold on
axis(limits)
plot(X2(1,:),Y2(1,:),'r--','LineWidth',2)
for i=2:length(Coord1)
    plot(X1(i,:),Y1(i,:),'b','LineWidth',5)
    plot(X2(i,:),Y2(i,:),'r--','LineWidth',2)
end
stitle = sprintf('Undeformed & Deformed Structure (magnification factor: %d)',k);
title(stitle)
function [K,P] = build_KP(nnode,node_coor,nelem,elemdata,nforce,forcedata)
%node_coor is the locations of the nodes
%elemdata is the data for each element 
%nelem labeling 5 different types of elements
%forcedata is the forces acting at which local node (Need add anotherforce?
% Initialize K and P
K = zeros(2 * nnode);
P = zeros(2 * nnode, 1);
%Global Assemby
    for k=1:nelem
        %Extract element data
        node1 = elemdata(k, 1);
        node2 = elemdata(k, 2);
        A = elemdata(k, 3);
        E = elemdata(k, 4);
        
        %nodal coordinates
        x1 = node_coor(node1, 1);
        y1 = node_coor(node1, 2);
        x2 = node_coor(node2, 1);
        y2 = node_coor(node2, 2);
        %Element length
        L = sqrt((x2 - x1)^2 + (y2 - y1)^2) * 12;
    
        l=(x2-x1)*12/L;    %constant calculated for the truss
        m=(y2-y1)*12/L;    %constant calculated for the truss
        
        % Now, the values are fed to the elemental matrix according to the
        % standard procedure c^2 cs -c^2 -cs etc...
        ke=((A*E)/L)*[l*l,m*l,-l*l,-m*l;m*l,m*m,-m*l,-m*m;-l*l,-m*l,l*l,m*l;-m*l,-m*m,m*l,m*m];
        
        % Here, we globalize the global matrix according to the respective node
        % and respective displacement
        sctr=[2*node1-1 2*node1 2*node2-1 2*node2];
        K(sctr,sctr)=K(sctr,sctr)+ke;
    end
    
    for i = 1:nforce
        % Extract force data
        node = forcedata(i, 1);
        dof = forcedata(i, 2);
        value = forcedata(i, 3);
        
        % Map to global degree of freedom index
        global_dof = 2 * (node -1) + dof
       
        % Assign the force value to the corresponding entry in the force vector P
        P(global_dof) = P(global_dof) + value;
    end
end
function [K,P] = bound_cond(K,P,ndisp,dispdata,M)
   % Loop over each displacement boundary condition
    for i = 1:ndisp
        % Extract displacement boundary condition data
        node = dispdata(i, 1);
        dof = dispdata(i, 2);
        value = dispdata(i, 3);

        % Map to global degree of freedom index
        global_dof = 2 * (node -1) + dof;

        % Apply displacement boundary condition by modifying stiffness matrix and force vector
        K(global_dof, global_dof) = K(global_dof, global_dof)+ M;

        % Modify force vector P
        P(global_dof) = P(global_dof) + M * value;
    end
    disp(K)
    disp(P)
end
function [Ps,F,Sigma] = forces(nnode,node_coor,nelem,elemdata,ndisp,dispdata,U,M)
    % Initialize Ps and F
    Ps = zeros(nnode, 2); % Reaction forces
    F = zeros(2*nnode, 1); % Element forces
    Sigma = zeros(2*nnode, 1); % Element stresses
    

    for k = 1:nelem
        gdof1 = 2 * (elemdata(k, 1) - 1) + 1;
        gdof2 = 2 * (elemdata(k, 1) - 1) + 2;
        gdof3 = 2 * (elemdata(k, 2) - 1) + 1;
        gdof4 = 2 * (elemdata(k, 2) - 1) + 2;

        % Material properties
        E = elemdata(k, 4);
        A = elemdata(k, 3);

        u1 = U(gdof1);
        v1 = U(gdof2);
        u2 = U(gdof3);
        v2 = U(gdof4);

        % Displacement vector 
        Ue = [u2-u1; v2-v1];

        % Nodal coordinates for the current element
        x1 = node_coor(elemdata(k, 1), 1);
        y1 = node_coor(elemdata(k, 1), 2);
        x2 = node_coor(elemdata(k, 2), 1);
        y2 = node_coor(elemdata(k, 2), 2);

        % Length of the element in inches
        L = sqrt((x2 - x1)^2 + (y2 - y1)^2);
        
        % Element vector in the current elements direction
        l=(x2-x1)/L;    %constant calculated for the truss
        m=(y2-y1)/L;    %constant calculated for the truss
        lm= [l; m];

        % Strain vector using the dot product
        epsilon = dot(Ue,lm) * 1/L/12; 

        % Stress vector
        Sigmae = E * epsilon;

        % Force vector
        Fe = A * Sigmae;

        % Accumulating the forces and stresses
        F(k) = Fe(1);
        Sigma(k) = Sigmae(1);
    end

    % Calculate support reactions
    coeff = zeros(nnode*2,1); 
    for i = 1:ndisp
        gdof = 2*(dispdata(i,1)-1) + dispdata(i,2); 
        coeff(gdof) = -M * U(gdof); 
    end 
    Ps = [coeff(1:2:end),coeff(2:2:end)];
end