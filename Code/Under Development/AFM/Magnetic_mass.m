%%% Generating differnt spin polarization on different real space layers                        %%%
%%% Reference: https://doi.org/10.1038/s41467-024-48542-4                                       %%%
%%%                                                                    Song Yae Wu (2025/11/23) %%%

clear all

%%-- System Parameters --%%
Delta = 0.6; ms = [0 0 1];
ms = ms/norm(ms);  % Normalize the magnetic moment vector

msx = ms(1); msy = ms(2); msz = ms(3);
ftn58_Sx = [[1 3 msx*Delta 0 0 0];[2 4 msx*Delta 0 0 0];[5 7 -1*msx*Delta 0 0 0];[6 8 -1*msx*Delta 0 0 0];];

ftn58_Sy = [[1 3 (-1i)*msy*Delta 0 0 0];[2 4 (-1i)*msy*Delta 0 0 0];[5 7 -1*(-1i)*msy*Delta 0 0 0];[6 8 -1*(-1i)*msy*Delta 0 0 0];];

ftn58_Sz = [[1 1 msz*Delta 0 0 0];[2 2 msz*Delta 0 0 0];
             [3 3 -msz*Delta 0 0 0];[4 4 -msz*Delta 0 0 0];
             [5 5 -msz*Delta 0 0 0];[6 6 -msz*Delta 0 0 0];
             [7 7 msz*Delta 0 0 0];[8 8 msz*Delta 0 0 0];];
ftn58 = [ftn58_Sx;ftn58_Sy;ftn58_Sz];

nbond = length(ftn58);
ftn58 = [(1:nbond)' ftn58];
ftn58 = [[8 nbond 0 0 0 0 0 ];ftn58];

save ftn58.mat ftn58
eval('run TBHmftn.m');
copyfile('ftn58sparse.mat','Merge_ftn58sparse/magnetic_mass_ftn58sparse.mat');