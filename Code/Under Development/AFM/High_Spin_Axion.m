%%% Program to Generate ftn58 Fromat from Lattice Tight Binding Model For Gamma matrix TI model %%%
%%% Reference: https://doi.org/10.1038/s41467-024-48542-4                                       %%%
%%%                                                                    Song Yae Wu (2025/11/11) %%%

clear all

%%-- System Parameters --%%
M = 1; Bx = 0.6; By = 0.6; Bz = 0.6;
Ax = 1.0; Ay = 1.0; Az = 1.0;
Delta = 0.0; ms = [0 0 1];

% ----------------------------------------------------------------------------------
%%--First Term --%%
%%% Gamma0
ftn58_G0_11 = [[1 1 (M-2*Bx-2*By-2*Bz) 0 0 0];[1 1 Bx 1 0 0];[1 1 Bx -1 0 0]...
              ;[1 1 By 0 1 0];[1 1 By 0 -1 0];[1 1 Bz 0 0 1];[1 1 Bz 0 0 -1]];

ftn58_G0_22 = ftn58_G0_11;
ftn58_G0_22(:,1:2) = ftn58_G0_11(:,1:2) + 1;
ftn58_G0_22(:,3)   = (-1)*ftn58_G0_11(:,3);

ftn58_G0_33 = ftn58_G0_11;
ftn58_G0_33(:,1:2) = ftn58_G0_11(:,1:2) + 2;

ftn58_G0_44 = ftn58_G0_11;
ftn58_G0_44(:,1:2) = ftn58_G0_11(:,1:2) + 3;
ftn58_G0_44(:,3)   = (-1)*ftn58_G0_11(:,3);

ftn58_G0    = [ftn58_G0_11;ftn58_G0_22;ftn58_G0_33;ftn58_G0_44];

%%% Gamma1
ftn58_G1 = [[1 4 Ax*(1/2i) 1 0 0];[2 3 Ax*(1/2i) 1 0 0];[3 2 Ax*(1/2i) 1 0 0];[4 1 Ax*(1/2i) 1 0 0];
            [1 4 -Ax*(1/2i) -1 0 0];[2 3 -Ax*(1/2i) -1 0 0];[3 2 -Ax*(1/2i) -1 0 0];[4 1 -Ax*(1/2i) -1 0 0]];

%%% Gamma2
ftn58_G2 = [[1 4 (-1i)*Ay*(1/2i) 0 1 0];[1 4 (-1)*(-1i)*Ay*(1/2i) 0 -1 0];
            [2 3 (-1i)*Ay*(1/2i) 0 1 0];[2 3 (-1)*(-1i)*Ay*(1/2i) 0 -1 0];
            [3 2 (1i)*Ay*(1/2i) 0 1 0];[3 2 (-1)*(1i)*Ay*(1/2i) 0 -1 0];
            [4 1 (1i)*Ay*(1/2i) 0 1 0];[4 1 (-1)*(1i)*Ay*(1/2i) 0 -1 0];];

%%% Gamma3
ftn58_G3 = [[1 2 Az*(1/2i) 0 0 1];[1 2 -Az*(1/2i) 0 0 -1];
            [2 1 Az*(1/2i) 0 0 1];[2 1 -Az*(1/2i) 0 0 -1];
            [3 4 -Az*(1/2i) 0 0 1];[3 4 Az*(1/2i) 0 0 -1];
            [4 3 -Az*(1/2i) 0 0 1];[4 3 Az*(1/2i) 0 0 -1];];

%%--Second Term --%%
msx = ms(1); msy = ms(2); msz = ms(3);
ftn58_Sx = [[1 3 msx*Delta 0 0 0];[2 4 msx*Delta 0 0 0];[3 1 msx*Delta 0 0 0];[4 2 msx*Delta 0 0 0]];
ftn58_Sy = [[1 3 (-1i)*msy*Delta 0 0 0];[2 4 (-1i)*msy*Delta 0 0 0];
             [3 1 (1i)*msy*Delta 0 0 0];[4 2 (1i)*msy*Delta 0 0 0]];
ftn58_Sz = [[1 1 msz*Delta 0 0 0];[2 2 msz*Delta 0 0 0];
             [3 3 -msz*Delta 0 0 0];[4 4 -msz*Delta 0 0 0]];
ftn58 = [ftn58_G0;ftn58_G1;ftn58_G2;ftn58_G3;ftn58_Sx;ftn58_Sy;ftn58_Sz];

nbond = length(ftn58);
ftn58 = [(1:nbond)' ftn58];
ftn58 = [[4 nbond 0 0 0 0 0 ];ftn58];

save ftn58.mat ftn58
eval('run TBHmftn.m');
eval('run band_ftn.m');